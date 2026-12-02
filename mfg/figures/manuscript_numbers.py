"""Numbers quoted in the manuscript's Results, recomputed into results/manuscript_numbers.tsv (first row: input set).
Keys match v1's manuscript_numbers_eukrep.tsv, so the two can be compared row by row.

Usage: python -m mfg.figures.manuscript_numbers (figures/manuscript_numbers.sh)
"""

import argparse
import csv
import re
import statistics
from collections import Counter

import pandas as pd

from mfg.common.paths import RESULTS, results_dir, stage_dir

## === START: Paths === ##
METAEUK_ROOT = stage_dir("metaeuk")
EUKREP_ROOT = stage_dir("eukrep")
REVIEW = results_dir("review")
UNUSABLE = stage_dir("inventory") / "unusable_inputs.tsv"
OUT = RESULTS / "manuscript_numbers.tsv"

rows: list[tuple[str, object, str]] = []
## === END: Paths === ##


## === START: Helpers === ##
def put(key, value, note=""):
    """Record one number (and print it for the log)."""
    rows.append((key, value, note))
    print(f"{key}\t{value}\t{note}", flush=True)


def quartiles(values: list[float]) -> str:
    """Median (IQR), or the single value when there are too few to split."""
    if len(values) < 2:
        return f"{values[0]:.0f}" if values else "NA"
    q = statistics.quantiles(values, n=4)
    return f"{statistics.median(values):.0f} (IQR {q[0]:.0f}-{q[2]:.0f})"


def input_sizes() -> list[tuple[str, int, int]]:
    """(assembly, input contigs, input bp) from 03's input_contigs.txt and the contig lengths in 02's eukrep_calls.tsv."""
    sizes = []
    for listing in sorted(METAEUK_ROOT.glob("*/metaeuk/input_contigs.txt")):
        contigs = set(listing.read_text().split())
        if not contigs:
            continue
        assembly_id = listing.parent.parent.name
        calls = pd.read_csv(EUKREP_ROOT / assembly_id / "eukrep" / "eukrep_calls.tsv", sep="\t",
                            usecols=["contig", "length_bp"])
        sizes.append((assembly_id, len(contigs), int(calls.loc[calls["contig"].isin(contigs), "length_bp"].sum())))
    return sizes


def clade_leaves(newick, name):
    """Leaf IDs under the internal node `name` of a Newick string."""
    match = re.search(r"\)" + re.escape(name) + r"[:,);]", newick)
    if not match:
        return []
    depth, i = 0, match.start()
    while True:
        depth += {")": 1, "(": -1}.get(newick[i], 0)
        if newick[i] == "(" and depth == 0:
            break
        i -= 1
    return re.findall(r"[(,]([^(),:]+):", newick[i:match.start() + 1])
## === END: Helpers === ##


## === START: Entry point === ##
def main() -> None:
    """Recomputes every number and writes OUT."""
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    # 01: readable inputs
    # Kept as the first row so the table lines up with v1's and the published run's (the only set since D65).
    put("input_set", "eukrep", "every contig EukRep calls eukaryotic (D34, D65)")
    if UNUSABLE.exists():
        with open(UNUSABLE) as handle:
            put("unusable_assemblies", sum(1 for _ in handle) - 1, "03a unusable_inputs.tsv")
    else:
        put("unusable_assemblies", "NA", "03a not run")

    # 03: input contigs and predicted proteins
    sizes = input_sizes()
    put("assemblies_with_input_contigs", len(sizes), "03 input_contigs.txt")
    put("input_contigs_in_those", sum(n for _, n, _ in sizes), "")
    put("input_bp_in_those", sum(bp for _, _, bp in sizes), "")

    lengths, per_assembly = [], []
    for assembly_id, _, _ in sizes:
        n = 0
        with open(METAEUK_ROOT / assembly_id / "metaeuk" / "predicted_proteins.fasta") as fasta:
            length = 0
            for line in fasta:
                if line.startswith(">"):
                    if n:
                        lengths.append(length)
                    n += 1
                    length = 0
                else:
                    length += len(line.strip())
            if n:
                lengths.append(length)
        per_assembly.append(n)
    with_proteins = [n for n in per_assembly if n]
    put("assemblies_with_proteins", len(with_proteins), "")
    put("assemblies_no_predictions", sum(1 for n in per_assembly if not n), "input contigs but no MetaEuk prediction")
    put("proteins_total", len(lengths), "")
    put("proteins_per_assembly", quartiles(with_proteins), "median (IQR), assemblies with proteins")
    put("proteins_per_assembly_max", max(with_proteins), "")
    put("protein_length_aa", quartiles(lengths), "median (IQR)")
    put("protein_length_mean_aa", f"{statistics.fmean(lengths):.0f}", "")
    put("proteins_under_100_aa_pct", f"{100 * sum(1 for x in lengths if x < 100) / len(lengths):.1f}", "")

    # 04: where the calls fall
    summary = pd.read_csv(REVIEW / "review_summary.tsv", sep="\t")
    total = int(summary["proteins"].sum())
    for column in ["Fungi", "Other eukaryotes", "Bacteria", "Archaea", "Viruses", "Cellular organisms only", "Unclassified"]:
        n = int(summary[column].sum())
        put(f"calls_{column.lower().replace(' ', '_')}", n, f"{100 * n / total:.1f}% of {total:,}")
    put("assemblies_with_fungal_calls", int((summary["Fungi"] > 0).sum()), "")
    put("assemblies_with_supported_fungal_calls", int((summary["fungal_no_caution"] > 0).sum()), "")
    put("fungal_calls_per_assembly", quartiles(summary.loc[summary["Fungi"] > 0, "Fungi"].tolist()),
        "median (IQR), assemblies with fungal calls")

    # Main tree: proteins under each named clade arc (leaves are in layout order).
    leaves = pd.read_csv(REVIEW / "itol/main_tree/leaf_data.tsv", sep="\t")
    arcs = pd.read_csv(REVIEW / "itol/main_tree/clade_arcs.tsv", sep="\t")
    position = {leaf_id: i for i, leaf_id in enumerate(leaves["id"])}
    clades = []
    for arc in arcs.itertuples():
        lo, hi = sorted((position[arc.first_id], position[arc.last_id]))
        part = leaves.iloc[lo:hi + 1]
        clades.append((int(part["proteins"].sum()), arc.name, part["group"].iloc[0]))
    for proteins, name, group in sorted(clades, reverse=True)[:15]:
        put(f"main_clade:{name}", proteins, group)

    newick = (REVIEW / "itol/main_tree/tree.nwk").read_text()
    proteins_of = dict(zip(leaves["id"], leaves["proteins"]))
    for name in ["Chlorophyta", "Streptophyta", "Bacillariophyta", "Dinophyceae", "Metazoa", "Haptista", "Rhodophyta"]:
        put(f"subclade:{name}", int(sum(proteins_of.get(i, 0) for i in clade_leaves(newick, name))), "main tree")
    for leaf in leaves.sort_values("proteins", ascending=False).head(8).itertuples():
        put(f"main_leaf:{leaf.label}", leaf.proteins, leaf.group)

    # 06: fungal calls
    evidence = pd.read_csv(REVIEW / "fungal_call_evidence_all.tsv", sep="\t", low_memory=False)
    verdicts = evidence["verdict"].value_counts()
    put("fungal_calls", len(evidence), "")
    put("fungal_supported", int(verdicts.get("supported", 0)), f"{100 * verdicts.get('supported', 0) / len(evidence):.1f}%")
    put("fungal_weak", int(verdicts.get("weak", 0)), "")
    cautions = Counter()
    for text in evidence["cautions"].dropna():
        for caution in str(text).split(";"):
            caution = caution.strip()
            if caution:
                cautions[caution.split(" (")[0]] += 1
    for caution, n in cautions.most_common():
        put(f"caution:{caution}", n, f"{100 * n / len(evidence):.1f}% of fungal calls")
    reasons = evidence.loc[evidence["verdict"] == "weak", "cautions"].fillna("").map(
        lambda t: len([c for c in str(t).split(";") if c.strip()]))
    put("weak_calls_with_one_caution", int((reasons == 1).sum()), "")
    identity = pd.to_numeric(evidence["best_hit_identity"], errors="coerce")
    for verdict in ("supported", "weak"):
        values = identity[evidence["verdict"] == verdict].dropna()
        put(f"best_hit_identity_{verdict}", f"{values.median():.3f}", f"median; n={len(values):,}")
    put("fungal_calls_with_identity", int(identity.notna().sum()), "")
    put("fungal_calls_identity_below_50pct", int((identity < 0.5).sum()), "")
    put("fungal_calls_with_2plus_hits", int((pd.to_numeric(evidence["n_hits"], errors="coerce") >= 2).sum()), "")
    # 06's hit flags (D22, D28).
    single = evidence["single_hit"].astype(str).eq("True")
    put("fungal_calls_single_hit", int(single.sum()), f"{100 * single.mean():.1f}% of fungal calls")
    put("fungal_calls_single_hit_species_or_below", int((single & evidence["call_rank"].isin(
        ["species", "strain", "subspecies", "varietas", "forma specialis", "no rank"])).sum()), "")
    nonfungal = evidence["nonfungal_hits"].astype(str).eq("True")
    put("fungal_calls_mostly_nonfungal_hits", int(nonfungal.sum()), f"{100 * nonfungal.mean():.1f}% of fungal calls")
    searched = pd.to_numeric(evidence["search_hits"], errors="coerce")
    put("fungal_calls_second_search_with_hits", int((searched > 0).sum()), "second search, up to 300 hits")
    fraction = pd.to_numeric(evidence["search_fungal_fraction"], errors="coerce")
    put("second_search_fungal_fraction_median", f"{fraction.median():.3f}", "median over calls with hits")
    ratio = pd.to_numeric(evidence["best_nonfungal_bits_ratio"], errors="coerce")
    put("fungal_calls_any_nonfungal_hit", int(ratio.notna().sum()), "second search")
    put("fungal_calls_nonfungal_within_90pct", int((ratio >= 0.9).sum()), "best non-fungal hit >= 90% of best bit score")
    only_single = evidence["cautions"].fillna("").map(
        lambda t: [c.strip().split(" (")[0] for c in str(t).split(";") if c.strip()] == ["call rests on a single database hit"])
    put("weak_only_single_hit", int(only_single.sum()), "calls weak by the single-hit caution alone")

    fungal_leaves = pd.read_csv(REVIEW / "itol/fungal_tree/leaf_data.tsv", sep="\t")
    for phylum, part in fungal_leaves.groupby("lineage").agg(
            proteins=("proteins", "sum"), supported=("supported", "sum")).sort_values("proteins", ascending=False).iterrows():
        put(f"fungal_phylum:{phylum}", int(part["proteins"]), f"supported {int(part['supported'])}")
    for leaf in fungal_leaves.sort_values("proteins", ascending=False).head(10).itertuples():
        put(f"fungal_leaf:{leaf.label}", leaf.proteins,
            f"supported {leaf.supported}; assemblies {leaf.assemblies}; median identity {leaf.median_identity}")
    for leaf in fungal_leaves.sort_values("supported", ascending=False).head(10).itertuples():
        put(f"fungal_leaf_by_supported:{leaf.label}", leaf.supported,
            f"of {leaf.proteins}; assemblies {leaf.assemblies}; median identity {leaf.median_identity}")
    put("fungal_tree_leaves", len(fungal_leaves), "")
    put("main_tree_leaves", len(leaves), "")

    with open(OUT, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["key", "value", "note"])
        writer.writerows(rows)
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
## === END: Entry point === ##
