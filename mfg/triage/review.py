"""06_review: judges every fungal call of 04 against its evidence and draws the pooled taxonomy trees, into
results/06_review/ only (no per-assembly output; D44). Run through pipeline/06_review.sh.

Usage: python -m mfg.triage.review [--trees-only]
"""

import argparse
from pathlib import Path

import pandas as pd

from mfg.common.io import write_tsv
from mfg.common.paths import SAMPLE_METADATA, results_dir, stage_dir
from mfg.common.regions import basin
from mfg.common.settings import load
from mfg.common.taxonomy import REVIEW_GROUPS as GROUPS
from mfg.common.taxonomy import ROOT_ONLY, UNCLASSIFIED, Taxonomy
from mfg.trees.circular import phylum_order
from mfg.trees.draw import plot_tree
from mfg.trees.export import leaf_ids, to_newick, write_itol
from mfg.trees.figure import TreeFigure
from mfg.trees.model import build_tree
from mfg.trees.style import FUNGAL_RANKS
from mfg.triage.evidence import (
    contig_context,
    hit_summary,
    judge_fungal_calls,
    load_assembly,
    target_taxids,
    thresholds,
)
from mfg.triage.search import search_summary


## === START: Inputs === ##
def finished_assemblies(triage_root: Path, metaeuk_root: Path):
    """(assembly_id, assignments, proteins) for every assembly with non-empty 04 assignments."""
    for assignments in sorted(triage_root.glob("*/taxonomic_triage/taxonomy_assignments.tsv")):
        assembly_id = assignments.parts[-3]
        proteins = metaeuk_root / assembly_id / "metaeuk" / "predicted_proteins.fasta"
        if assignments.stat().st_size and proteins.exists():
            yield assembly_id, assignments, proteins


def assembly_basins() -> dict[str, str]:
    """Assembly (run accession) -> ocean basin, for runs with coordinates."""
    if not SAMPLE_METADATA.exists():
        return {}
    coords = pd.read_csv(SAMPLE_METADATA)
    return {run: basin(lat, lon) for run, lat, lon in zip(coords["run_accession"], coords["lat"], coords["lon"])
            if pd.notna(lat) and pd.notna(lon)}
## === END: Inputs === ##


## === START: Trees === ##
def tree_cuts(setting: str) -> list[str]:
    """REVIEW_FUNGAL_TREE_CUTS as a list of ranks."""
    ranks = [rank.strip() for rank in setting.split(",") if rank.strip()]
    if any(rank not in FUNGAL_RANKS for rank in ranks):
        raise SystemExit(f"ERROR: REVIEW_FUNGAL_TREE_CUTS takes ranks from {', '.join(FUNGAL_RANKS)}, not {setting!r}")
    return ranks


def attach_review(table, evidence, assembly_id):
    """Adds assembly_id, verdict, the two hit flags and best-hit identity to each protein, for the trees."""
    table = table.assign(assembly_id=assembly_id, verdict="", single_hit=False, nonfungal_hits=False,
                         best_hit_identity=float("nan"))
    if not evidence.empty:
        table["verdict"] = table["protein_id"].map(dict(zip(evidence["protein_id"], evidence["verdict"]))).fillna("")
        for flag in ("single_hit", "nonfungal_hits"):
            table[flag] = table["protein_id"].map(dict(zip(evidence["protein_id"], evidence[flag]))) \
                .fillna(False).astype(bool)
        identity = dict(zip(evidence["protein_id"], evidence["best_hit_identity"]))
        table["best_hit_identity"] = pd.to_numeric(table["protein_id"].map(identity), errors="coerce").astype(float)
    return table


def draw_tree(root, figure, out_dir: Path, name, itol_dir, itol_name):
    """One tree as <name>_circular, plus <name>.nwk and the iTOL export in itol_dir/itol_name."""
    layout = plot_tree(root, figure, out_dir / name)
    if layout:
        (out_dir / f"{name}.nwk").write_text(to_newick(root, leaf_ids(layout)))
        if itol_dir:
            write_itol(root, layout, figure, itol_dir / itol_name)
    return layout


def tree_outputs(table, taxonomy, label, out_dir: Path, basin_of, min_leaf_proteins, cuts, itol_dir=None):
    """Main tree, fungal close-up and the fungal trees cut at `cuts`, with Newick (and iTOL) exports."""
    for path in list(out_dir.glob("taxonomy_tree*")) + list(out_dir.glob("fungal_tree*")):
        path.unlink()
    counts = table["group"].value_counts()
    cellular, unclassified = int(counts.get(ROOT_ONLY, 0)), int(counts.get(UNCLASSIFIED, 0))
    summary = {"placed": len(table) - cellular - unclassified, "cellular only": cellular,
               "unclassified": unclassified}
    rings = table["assembly_id"].nunique() > 1

    root, drawn = build_tree(table, taxonomy, min_leaf_proteins)
    subtitle = (f"{drawn:,} proteins placed by the taxonomy call. "
                f"Levels down to order; clades under {min_leaf_proteins} proteins folded into \"other\".")
    figure = TreeFigure(f"{label}: where the protein calls fall", subtitle, summary, basin_of, rings, False)
    draw_tree(root, figure, out_dir, "taxonomy_tree", itol_dir, "main_tree")

    fungal = table["group"] == "Fungi"
    if not fungal.any():
        return
    root, drawn = build_tree(table[fungal], taxonomy, 1, fungi_only=True)
    n_weak = int((table.loc[fungal, "verdict"] == "weak").sum())
    subtitle = (f"{drawn:,} fungal calls ({drawn - n_weak:,} supported, {n_weak:,} weak), from Fungi down "
                "to species; nothing folded.")
    figure = TreeFigure(f"{label}: fungal calls in detail", subtitle, None, basin_of, rings, True, closeup=True)
    layout = draw_tree(root, figure, out_dir, "fungal_tree", itol_dir, "fungal_tree")

    # The same calls rolled up to one rank, small enough to name every leaf (D55).
    order = phylum_order(layout.leaves)
    for rank in cuts:
        root, drawn = build_tree(table[fungal], taxonomy, 1, fungi_only=True, deepest=rank)
        subtitle = (f"The same {drawn:,} fungal calls ({drawn - n_weak:,} supported, {n_weak:,} weak), each counted "
                    f"at its {rank}. \"(no {rank})\" holds calls that stop above {rank} and taxa NCBI gives no {rank}.")
        figure = TreeFigure(f"{label}: fungal calls by {rank}", subtitle, None, basin_of, rings, True,
                            closeup=True, leaf_names=True, phylum_order=order)
        draw_tree(root, figure, out_dir, f"fungal_tree_{rank}", itol_dir, f"fungal_tree_{rank}")
## === END: Trees === ##


## === START: Trees only === ##
def redraw_trees(tables, taxonomy, results: Path, min_leaf_proteins, cuts) -> None:
    """Pooled trees from the saved fungal_call_evidence_all.tsv, without judging the calls again (D48)."""
    evidence = pd.read_csv(results / "fungal_call_evidence_all.tsv", sep="\t", dtype={"protein_id": str},
                           keep_default_na=False, na_values=[""])
    by_assembly = dict(tuple(evidence.groupby("assembly_id", sort=False)))
    unknown = set(by_assembly) - set(tables)
    if unknown:
        raise SystemExit(f"ERROR: {len(unknown)} assemblies in the saved evidence have no 04 output; rerun 06 in full.")
    for assembly_id, table in tables.items():
        tables[assembly_id] = attach_review(table, by_assembly.get(assembly_id, evidence.iloc[:0]), assembly_id)
    pooled = pd.concat(tables.values(), ignore_index=True)
    fungal = int((pooled["group"] == "Fungi").sum())
    # The saved verdicts must cover today's fungal calls, or the trees would mix two runs.
    if fungal != len(evidence):
        raise SystemExit(f"ERROR: 04 has {fungal:,} fungal calls, the saved evidence {len(evidence):,}; rerun 06 in full.")
    tree_outputs(pooled, taxonomy, f"All {len(tables):,} reviewed assemblies", results, assembly_basins(),
                 min_leaf_proteins, cuts, itol_dir=results / "itol")
    print(f"Pooled trees redrawn in {results} from the saved evidence.", flush=True)
## === END: Trees only === ##


## === START: Entry point === ##
def main() -> None:
    """Review every finished assembly, then write the pooled tables and trees."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--trees-only", action="store_true",
                        help="redraw the pooled trees from the saved evidence table, skipping the review")
    args = parser.parse_args()
    settings = load("databases", "review")
    limits = thresholds()
    cuts = tree_cuts(settings["REVIEW_FUNGAL_TREE_CUTS"])
    taxonomy = Taxonomy(settings["TAXDUMP_DIR"])
    taxonomy_db = settings["UNIPROTKB_DB"]
    results = results_dir("review")
    results.mkdir(parents=True, exist_ok=True)
    triage_root = stage_dir("taxonomy")

    tables = {a: load_assembly(asg, prot) for a, asg, prot in finished_assemblies(triage_root, stage_dir("metaeuk"))}
    print(f"Assemblies with finished 04 output: {len(tables)}", flush=True)
    if not tables:
        return
    if args.trees_only:
        redraw_trees(tables, taxonomy, results, int(settings["REVIEW_MIN_TREE_LEAF_PROTEINS"]), cuts)
        return
    search = search_summary(stage_dir("review") / "fungal_search", taxonomy)
    if not search:
        print("WARNING: no second search; the fungal-hit caution is skipped.", flush=True)
    search_by_assembly = {}
    for (assembly_id, protein_id), row in search.items():
        search_by_assembly.setdefault(assembly_id, {})[protein_id] = row
    targets = {t for table in tables.values() for t in table.loc[table["group"] == "Fungi", "metaeuk_target"]}
    print(f"Looking up the source organism of {len(targets)} MetaEuk reference proteins.", flush=True)
    target_taxa = target_taxids(targets, f"{taxonomy_db}.lookup", f"{taxonomy_db}_mapping") if targets else {}

    summary_rows, evidence_by_assembly = [], {}
    for assembly_id, table in tables.items():
        triage = triage_root / assembly_id / "taxonomic_triage"
        hits = None
        if (triage / "taxonomy_hits.tsv.gz").exists():
            params = triage / "run_parameters.tsv"
            realigned = params.exists() and "hit_alignments\tquery_realigned" in params.read_text()
            hits = hit_summary(triage / "taxonomy_hits.tsv.gz", table.loc[table["group"] == "Fungi", "protein_id"],
                               realigned)
        evidence = judge_fungal_calls(table, contig_context(table), taxonomy, target_taxa, limits, hits,
                                      search_by_assembly.get(assembly_id))
        evidence_by_assembly[assembly_id] = evidence
        tables[assembly_id] = table = attach_review(table, evidence, assembly_id)
        counts = table["group"].value_counts()
        weak = int((evidence["verdict"] == "weak").sum()) if not evidence.empty else 0
        summary_rows.append({"assembly_id": assembly_id, "proteins": len(table),
                             "classified": int(len(table) - counts.get(UNCLASSIFIED, 0) - counts.get(ROOT_ONLY, 0)),
                             **{g: int(counts.get(g, 0)) for g in GROUPS},
                             "fungal_weak": weak, "fungal_no_caution": len(evidence) - weak})
        print(f"[{assembly_id}] {len(table):,} proteins, {len(evidence)} fungal-flagged ({weak} weak).", flush=True)

    summary = pd.DataFrame(summary_rows)
    write_tsv(summary, results / "review_summary.tsv")
    all_evidence = [e.assign(assembly_id=a) for a, e in evidence_by_assembly.items() if not e.empty]
    if all_evidence:
        combined = pd.concat(all_evidence, ignore_index=True)
        combined = combined[["assembly_id"] + [c for c in combined.columns if c != "assembly_id"]]
    else:
        combined = pd.DataFrame(columns=["assembly_id", "protein_id", "verdict", "cautions"])
    write_tsv(combined, results / "fungal_call_evidence_all.tsv")
    tree_outputs(pd.concat(tables.values(), ignore_index=True), taxonomy, f"All {len(tables):,} reviewed assemblies",
                 results, assembly_basins(), int(settings["REVIEW_MIN_TREE_LEAF_PROTEINS"]), cuts,
                 itol_dir=results / "itol")
    print(f"Summary and pooled trees in {results}", flush=True)


if __name__ == "__main__":
    main()
## === END: Entry point === ##
