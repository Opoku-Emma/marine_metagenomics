"""Project directories and stage names, so no module spells out an output path itself.
Stages are numbered in run order; taxonomy keeps one folder per reference database (D66)."""

from pathlib import Path

## === START: Directories === ##
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUTPUT = ROOT / "output"
RESULTS = ROOT / "results"
# The pipeline diagram lives here, tracked, since results/ is not (D77).
DOCS = ROOT / "docs"
# Every assembly directory, one per line; never edited by the pipeline.
ALL_ASSEMBLIES = DATA / "contigs.txt"
# The pipeline's manifest: a fixed list of 50 small or medium runs of the included sample types (D73, D75).
MANIFEST = DATA / "contigs_included.txt"
# ENA coordinates, dates and sequencing metadata per run (fetched once from the ENA Portal API, D76).
SAMPLE_METADATA = DATA / "sample_metadata.csv"
# The curated R metadata joined to SAMPLE_METADATA, with basins, assembly statistics and sample types (data/README.md).
JOINED_METADATA = DATA / "joined_metadata.csv"
# Each run's ocean region and basin from its ENA coordinates, as the site map draws them (D50).
RUN_BASINS = RESULTS / "site_map" / "run_basins.csv"
# The metadata hand-off of 2026-11-12: each run's sample type with the record or paper it rests on (D60), plus the
# filled BioSample and satellite fields; its columns copied from JOINED_METADATA were dropped (D72).
FILLED_METADATA = DATA / "filled_metadata.csv"
# Which sample types stay in the analysis: the user edits its include column (yes/no); the tests and the metadata
# summary read it (D60, D61).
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
