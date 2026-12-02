"""Per-protein evidence behind 04's fungal calls (MetaEuk hit, length, reference organism, contig neighbours, hit
counts, second-search hits) and the weak/supported verdict. Used by 06_review."""

import re
from collections import Counter

import pandas as pd

from mfg.common.io import open_text, read_fasta
from mfg.common.settings import load
from mfg.common.taxonomy import FUNGI, ROOT_ONLY, UNCLASSIFIED, parse_lineage
from mfg.common.taxonomy import review_group_of as group_of

## === START: Settings === ##
HIT_COLUMNS = tuple(load("mmseqs2")["MMSEQS_HIT_COLUMNS"].split(","))


def thresholds() -> dict:
    """The review cautions' thresholds from config/review.sh."""
    s = load("review")
    return {
        "min_protein_aa": int(s["REVIEW_MIN_PROTEIN_AA"]),
        "max_metaeuk_evalue": float(s["REVIEW_MAX_METAEUK_EVALUE"]),
        "min_contig_fungal_fraction": float(s["REVIEW_MIN_CONTIG_FUNGAL_FRACTION"]),
        "min_contig_classified_proteins": int(s["REVIEW_MIN_CONTIG_CLASSIFIED_PROTEINS"]),
        "min_fungal_hit_fraction": float(s["REVIEW_MIN_FUNGAL_HIT_FRACTION"]),
        "min_taxonomy_hits": int(s["REVIEW_MIN_TAXONOMY_HITS"]),
    }
## === END: Settings === ##


## === START: MetaEuk headers === ##
# Headers: target|contig|strand|bitscore|evalue|n_exons|low|high|exon...; exon = low[l]:high[h]:length[kept length].
HEADER_FIELDS = ("metaeuk_target", "contig", "strand", "metaeuk_bitscore", "metaeuk_evalue",
                 "n_exons", "gene_low", "gene_high")
SPADES_CONTIG = re.compile(r"_length_(\d+)_cov_([0-9.]+)")


def parse_metaeuk_header(header: str) -> dict:
    """MetaEuk's protein header as fields, plus coding length and the SPAdes contig length and coverage."""
    parts = header.split("|")
    record = dict(zip(HEADER_FIELDS, parts[:len(HEADER_FIELDS)]))
    for key in ("metaeuk_bitscore", "n_exons", "gene_low", "gene_high"):
        record[key] = int(record[key])
    record["metaeuk_evalue"] = float(record["metaeuk_evalue"])
    # The bracketed number of each exon field is the length kept after MetaEuk trims overlaps.
    record["coding_nt"] = sum(int(exon.rsplit("[", 1)[1].rstrip("]"))
                              for exon in parts[len(HEADER_FIELDS):] if "[" in exon)
    match = SPADES_CONTIG.search(record["contig"])
    record["contig_length"] = int(match.group(1)) if match else pd.NA
    record["contig_coverage"] = float(match.group(2)) if match else pd.NA
    return record
## === END: MetaEuk headers === ##


## === START: Assembly tables === ##
def load_assembly(assignments_path, proteins_path) -> pd.DataFrame:
    """One row per protein: 04's call, its group, and MetaEuk's evidence."""
    calls = pd.read_csv(assignments_path, sep="\t", header=None, dtype=str, keep_default_na=False,
                        names=["protein_id", "taxid", "rank", "name", "lineage"])
    calls["taxid"] = calls["taxid"].astype(int)
    lineages = calls["lineage"].map(parse_lineage)
    calls["group"] = [group_of(t, lin) for t, lin in zip(calls["taxid"], lineages)]
    calls["lineage_ids"] = lineages
    header = pd.DataFrame([parse_metaeuk_header(p) for p in calls["protein_id"]], index=calls.index)
    table = pd.concat([calls, header], axis=1)
    lengths = {name: len(sequence) for name, sequence in read_fasta(proteins_path)}
    table["protein_aa"] = table["protein_id"].map(lengths).astype("Int64")
    return table


def neighbour_summary(names) -> str:
    """"Mamiellales x2; Pentapetalae" from the calls of a contig's other proteins."""
    counts = Counter(names)
    # Ties sorted by name: input order follows MMseqs2's threads, so most_common() alone varies between runs (D44).
    ranked = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    return "; ".join(f"{name} x{n}" if n > 1 else name for name, n in ranked)


def contig_context(table: pd.DataFrame) -> pd.DataFrame:
    """Per contig: how many proteins, how many classified, how many fungal."""
    rows = []
    for contig, proteins in table.groupby("contig", sort=False):
        classified = proteins[~proteins["group"].isin([UNCLASSIFIED, ROOT_ONLY])]
        groups = Counter(classified["group"])
        rows.append({
            "contig": contig,
            "contig_length": proteins["contig_length"].iloc[0],
            "contig_coverage": proteins["contig_coverage"].iloc[0],
            "n_proteins": len(proteins),
            "n_classified": len(classified),
            "n_fungal": groups.get("Fungi", 0),
            "fungal_fraction": groups.get("Fungi", 0) / len(classified) if len(classified) else pd.NA,
            "majority_group": groups.most_common(1)[0][0] if groups else UNCLASSIFIED,
            "groups": "; ".join(f"{g} {n}" for g, n in groups.most_common()),
            "calls": neighbour_summary(proteins["name"]),
        })
    return pd.DataFrame(rows)
## === END: Assembly tables === ##


## === START: Database hits === ##
def target_taxids(accessions, lookup_path, mapping_path) -> dict[str, int]:
    """UniProt accession -> NCBI taxid, streaming the database's .lookup and _mapping (~150M lines each) once."""
    wanted = {a.encode() for a in accessions}
    keys = {}
    with open(lookup_path, "rb") as handle:
        for line in handle:
            key, accession, _ = line.split(b"\t", 2)
            if accession in wanted:
                keys[key] = accession.decode()
    taxids = {}
    if keys:
        with open(mapping_path, "rb") as handle:
            for line in handle:
                key, taxid = line.split(b"\t", 1)
                if key in keys:
                    taxids[keys[key]] = int(taxid)
    return taxids


def hit_summary(hits_path, protein_ids, realigned: bool) -> dict:
    """Protein ID -> number of hits behind 04's call and the best one (scores kept only if `realigned`, D22/D23)."""
    wanted = set(protein_ids)
    summary = {}
    with open_text(hits_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] not in wanted:
                continue
            hit = dict(zip(HIT_COLUMNS, fields))
            taxid = int(hit["taxid"]) if hit["taxid"].isdigit() else 0
            entry = summary.setdefault(fields[0], {"n_hits": 0, "best": None})
            entry["n_hits"] += 1
            if realigned and (entry["best"] is None or float(hit["bits"]) > float(entry["best"]["bits"])):
                entry["best"] = {**hit, "taxid": taxid}
    return summary
## === END: Database hits === ##


## === START: Judging fungal calls === ##
def judge_fungal_calls(table, contexts, taxonomy, target_taxa, limits, hits=None, search=None) -> pd.DataFrame:
    """One row per fungal call with its cautions; "supported" = no caution applied, not proof of a fungus."""
    by_contig = contexts.set_index("contig")
    fungal = table[table["group"] == "Fungi"]
    rows = []
    for _, protein in fungal.iterrows():
        context = by_contig.loc[protein["contig"]]
        others = table[(table["contig"] == protein["contig"]) & (table["protein_id"] != protein["protein_id"])]
        target_taxid = target_taxa.get(protein["metaeuk_target"])
        target_is_fungal = None if target_taxid is None else FUNGI in taxonomy.lineage(target_taxid)

        cautions = []
        if pd.notna(protein["protein_aa"]) and protein["protein_aa"] < limits["min_protein_aa"]:
            cautions.append(f"short protein ({protein['protein_aa']} aa, under {limits['min_protein_aa']})")
        if protein["metaeuk_evalue"] > limits["max_metaeuk_evalue"]:
            cautions.append(f"weak MetaEuk hit (e-value {protein['metaeuk_evalue']:.1e}, "
                            f"above {limits['max_metaeuk_evalue']:g})")
        if context["n_classified"] >= limits["min_contig_classified_proteins"] \
                and context["fungal_fraction"] < limits["min_contig_fungal_fraction"]:
            cautions.append(f"contig mostly non-fungal ({context['n_fungal']} of "
                            f"{context['n_classified']} classified proteins fungal)")
        if target_is_fungal is False:
            cautions.append(f"MetaEuk's reference protein is not fungal ({taxonomy.name(target_taxid)})")
        hit = hits.get(protein["protein_id"]) if hits else None
        best = hit["best"] if hit else None
        # A single-hit call lands at that protein's species however distant the match (D28).
        single_hit = bool(hit) and hit["n_hits"] < limits["min_taxonomy_hits"]
        if single_hit:
            source = f"{best['target']}, {taxonomy.name(best['taxid'])}" if best else protein["name"]
            cautions.append(f"call rests on a single database hit ({source})")
        # The second search, not 04's own hits, which all fall inside the call (D22).
        alt = search.get(protein["protein_id"]) if search else None
        n_search = int(alt["n_hits"]) if alt else 0
        n_fungal = int(alt["n_fungal_hits"]) if alt else 0
        nonfungal_hits = n_search > 0 and n_fungal / n_search < limits["min_fungal_hit_fraction"]
        if nonfungal_hits:
            cautions.append(f"most database hits are not fungal ({n_fungal} of {n_search} in a wider search)")

        rows.append({
            "protein_id": protein["protein_id"],
            "verdict": "weak" if cautions else "supported",
            "cautions": "; ".join(cautions),
            "call_taxid": protein["taxid"],
            "call_name": protein["name"],
            "call_rank": protein["rank"],
            "protein_aa": protein["protein_aa"],
            "n_exons": protein["n_exons"],
            "coding_nt": protein["coding_nt"],
            "metaeuk_bitscore": protein["metaeuk_bitscore"],
            "metaeuk_evalue": protein["metaeuk_evalue"],
            "metaeuk_target": protein["metaeuk_target"],
            "metaeuk_target_taxid": target_taxid if target_taxid is not None else pd.NA,
            "metaeuk_target_name": taxonomy.name(target_taxid) if target_taxid is not None else "",
            "contig": protein["contig"],
            "contig_length": protein["contig_length"],
            "contig_coverage": protein["contig_coverage"],
            "contig_classified_proteins": context["n_classified"],
            "contig_fungal_proteins": context["n_fungal"],
            "other_proteins_on_contig": neighbour_summary(others["name"]),
            "n_hits": hit["n_hits"] if hit else pd.NA,
            "single_hit": single_hit,
            "best_hit_target": best["target"] if best else "",
            "best_hit_taxon": taxonomy.name(best["taxid"]) if best and best["taxid"] else "",
            "best_hit_evalue": float(best["evalue"]) if best else pd.NA,
            "best_hit_identity": float(best["fident"]) if best else pd.NA,
            "best_hit_query_coverage": float(best["qcov"]) if best else pd.NA,
            "search_hits": n_search if alt else pd.NA,
            "search_fungal_hits": n_fungal if alt else pd.NA,
            "search_fungal_fraction": round(n_fungal / n_search, 3) if n_search else pd.NA,
            "nonfungal_hits": nonfungal_hits,
            "best_nonfungal_taxon": alt["nonfungal_taxon"] if alt and isinstance(alt.get("nonfungal_taxon"), str)
            else "",
            "best_nonfungal_identity": alt.get("nonfungal_identity", pd.NA) if alt else pd.NA,
            "best_nonfungal_bits_ratio": alt.get("nonfungal_bits_ratio", pd.NA) if alt else pd.NA,
        })
    return pd.DataFrame(rows)
## === END: Judging fungal calls === ##
