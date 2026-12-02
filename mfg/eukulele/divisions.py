"""Checks 04b's fungal rule against NCBI: every source in a listed division must sit under FUNGAL_TAXID in the
taxdump, and no source in an unlisted division may (D56). Writes divisions.tsv; exits 1 on a mismatch.

Usage: python -m mfg.eukulele.divisions TAX_TABLE OUT_DIR
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

from mfg.common.io import write_tsv
from mfg.common.settings import load
from mfg.common.taxonomy import FUNGI, Taxonomy
from mfg.eukulele.flag import fungal_rule

# Taxonomy_Basis reads "NCBI taxid 5599" (sometimes with a note after it) where the source has an NCBI taxid.
NCBI_TAXID = re.compile(r"^NCBI taxid (\d+)")


## === START: Division table === ##
def division_table(tax_table: pd.DataFrame, taxonomy: Taxonomy, supergroup: str,
                   divisions: frozenset[str]) -> pd.DataFrame:
    """Per supergroup and division: sources, sources with an NCBI taxid, how many of those are fungal, and the rule."""
    rows = []
    for (group, division), sources in tax_table.groupby(["Supergroup", "Division"]):
        taxids = sources["Taxonomy_Basis"].str.extract(NCBI_TAXID)[0].dropna().astype(int)
        fungal = sum(FUNGI in taxonomy.lineage(t) for t in taxids)
        listed = group == supergroup and division in divisions
        consistent = fungal == len(taxids) if listed else fungal == 0
        rows.append({"supergroup": group, "division": division, "sources": len(sources),
                     "with_ncbi_taxid": len(taxids), "ncbi_fungal": fungal, "rule_fungal": listed,
                     "consistent": consistent})
    return pd.DataFrame(rows)
## === END: Division table === ##


## === START: Entry point === ##
def main() -> None:
    """Write divisions.tsv and stop on any division the rule and NCBI disagree on."""
    parser = argparse.ArgumentParser(description="Check 04b's fungal divisions against the NCBI taxdump.")
    parser.add_argument("tax_table", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    # The table's first column is an unnamed pandas index.
    tax_table = pd.read_csv(args.tax_table, sep="\t", dtype=str, keep_default_na=False, index_col=0)
    supergroup, divisions = fungal_rule()
    table = division_table(tax_table, Taxonomy(load("databases")["TAXDUMP_DIR"]), supergroup, divisions)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(table, args.out_dir / "divisions.tsv")
    missing = divisions - set(table["division"])
    bad = table[~table["consistent"]]
    print(table.to_string(index=False))
    if missing or not bad.empty:
        sys.exit(f"ERROR: fungal rule disagrees with NCBI for {', '.join(bad['division'])}"
                 f"{'; listed but absent: ' + ', '.join(sorted(missing)) if missing else ''}.")
    print(f"Fungal rule matches NCBI for all {len(table)} divisions.")


if __name__ == "__main__":
    main()
## === END: Entry point === ##
