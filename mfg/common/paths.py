"""Project directories and stage names, so no module spells out an output path itself.
Stages are numbered in run order; taxonomy keeps one folder per reference database (D66)."""

from pathlib import Path

## === START: Directories === ##
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUTPUT = ROOT / "output"
RESULTS = ROOT / "results"
# Every assembly directory, one per line; never edited by the pipeline.
ALL_ASSEMBLIES = DATA / "contigs.txt"
# The pipeline's manifest: a fixed list of 50 small or medium runs of the included sample types (D73, D75).
MANIFEST = DATA / "contigs_included.txt"
# ENA coordinates, dates and sequencing metadata per run (setup/fetch_sample_metadata.sh; v1 results/srr_corr.csv).
SAMPLE_METADATA = DATA / "sample_metadata.csv"
# Curated per-run metadata (environment, material, continent) from R; joined to SAMPLE_METADATA by mfg.metadata.join.
CLEANED_METADATA = DATA / "cleaned_metadata.RDS"
JOINED_METADATA = DATA / "joined_metadata.csv"
# Each run's ocean region and basin from its ENA coordinates, as the site map draws them (D50); read by the join.
RUN_BASINS = RESULTS / "site_map" / "run_basins.csv"
# Contigs, assembled bp, mapped reads and SPAdes read pairs per run (mfg.metadata.assembly_stats, D59); read by the join.
ASSEMBLY_STATS = RESULTS / "assembly_stats" / "assembly_stats.tsv"
# The metadata hand-off of 2026-11-12: each run's sample type with the record or paper it rests on (D60), plus the
# filled BioSample and satellite fields; its columns copied from JOINED_METADATA were dropped (D72).
FILLED_METADATA = DATA / "filled_metadata.csv"
# Which sample types stay in the analysis: the user edits its include column (yes/no); the join, the tests and the
# metadata summary read it (D60, D61).
SAMPLE_TYPE_INCLUSION = DATA / "sample_type_inclusion.csv"
## === END: Directories === ##

## === START: Stages === ##
STAGES = {
    "inventory": "01_inventory",
    "eukrep": "02_eukrep",
    "metaeuk": "03_metaeuk",
    "taxonomy": "04_taxonomy/uniprotkb",
    "eukulele": "04_taxonomy/eukulele",
    "taxonomy_combined": "04_taxonomy/combined",
    "taxonomy_custom": "04_taxonomy/custom",
    "function": "05_function",
    "review": "06_review",
}


def stage_dir(stage: str) -> Path:
    """output/<NN_name> of a pipeline stage (output/04_taxonomy/<database> for taxonomy)."""
    return OUTPUT / STAGES[stage]


def results_dir(name: str) -> Path:
    """results/<NN_name> for a pipeline stage, results/<name> for a figure."""
    return RESULTS / STAGES.get(name, name)
## === END: Stages === ##
