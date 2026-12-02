# Marine fungal genomes

Taxonomic and functional annotation of the eukaryotic content of 5,514 public marine metagenomes.

The input is one metaSPAdes assembly per SRA run (run IDs in `data/srr_accessions.txt`). EukRep classifies contigs
as eukaryotic or prokaryotic; proteins are predicted on the eukaryotic contigs, and every protein is taxonomically
assigned and given a fungal flag and a functional annotation.

## Pipeline

| Stages | Step | Tools |
|---|---|---|
| 01, 02 | Check the assemblies; classify contigs >= 5 kb as eukaryotic or prokaryotic | seqkit, EukRep |
| 03-04 | Eukaryotic contigs: predict proteins, assign taxonomy | MetaEuk, MMseqs2 + UniProtKB |
| 04b-04d\* | Taxonomy against alternative reference databases, for comparison | EUKulele, MMseqs2 |
| 05 | Function of the eukaryotic proteins | eggNOG-mapper, dbCAN, MEROPS |
| 06\* | Evidence review of fungal calls; taxonomy trees | MMseqs2, ggtree |

\* Run only when named in `STAGES`; the default run is 01-05. Stages are numbered in run order; the published run
used other numbers (DECISIONS D66 maps them).

Versions, databases and parameters: [METHODS.md](METHODS.md). The reason for each method and threshold:
[DECISIONS.md](DECISIONS.md) (the D-numbers cited in code and config). Each stage's tool call on one sample:
[docs/pipeline_at_a_glance.sh](docs/pipeline_at_a_glance.sh).

## Requirements

- **Linux (x86-64) and bash >= 5.1.** Everything runs on one machine; no scheduler is needed.
- **[pixi](https://pixi.sh).** One environment per tool, pinned by the `pixi.toml` and `pixi.lock` in `envs/<tool>/`.
- **Memory and disk.** The UniProtKB stages need a large-memory machine; see [Hardware](#hardware).

## Setup

All commands run from the repository root.

### 1. Environments

```bash
bash setup/install_envs.sh                                   # every environment in config/environments.sh
ENVS="PROJECT_PIXI_MANIFEST MMSEQS_PIXI_MANIFEST" bash setup/install_envs.sh   # or some of them
```

### 2. Reference databases

Database paths are in `config/databases.sh`, relative to the repository root under `databases/`. Make `databases/` a
symlink to a disk with ~1 TB free, or edit the paths.

```bash
bash setup/build_uniprotkb.sh        # UniProtKB (Swiss-Prot + TrEMBL) as an MMseqs2 taxonomy database, NCBI taxdump
bash setup/fetch_annotation_dbs.sh   # eggNOG 5.0.2, dbCAN, MEROPS
```

- **UniProtKB release.** The paper used release 2026_03, which UniProt no longer serves (it offers only the current
  release; D26). `build_uniprotkb.sh` stops when the release differs. To build the current release, set
  `UNIPROT_RELEASE` in `config/databases.sh`; stages 03-06 will then differ somewhat from the published results.
- **dbCAN and MEROPS** are copied from a funannotate2 database folder (dbCAN 12.0, MEROPS 12.5). Put `dbCAN.hmm`,
  `merops.formatted.fa` and `funannotate-db-info.json` in `databases/funannotate2/` (`FUNANNOTATE_DB_DIR`) first.
- **Comparison databases (04b-04d)** use `fungi_mast_mmetsp`, a custom protein database (MycoCosm, MMETSP, EukProt,
  MAST SAGs; D56) expected in `databases/eukulele_fungi_mast_mmetsp/`. `setup/map_custom_taxids.sh` and
  `setup/build_custom_mmseqs_dbs.sh` build the MMseqs2 versions from it.

### 3. Inputs

Each manifest line is a run ID. The stages read `<ASSEMBLY_ROOT>/<run>/<run>_contigs.fasta.gz`, with `ASSEMBLY_ROOT`
set in `config/pipeline.sh` (default `assemblies/`, which may be a symlink).

| File | What it lists |
|---|---|
| `data/contigs.txt` | every assembly (5,513 runs) |
| `data/contigs_included.txt` | the default manifest: runs whose sample type has `include = yes` in `data/sample_type_inclusion.csv` (D61); rewritten at every pipeline start |
| `data/test_contigs.txt` | 100 runs for a test run |

`setup/assembly_stats.sh` also reads each run's `<run>_coverage.tsv.gz` and `<run>_spades.log.gz` from the same
folder. If stage 01 rejects inputs, `setup/repair_inputs.sh` rescues files that are complete gzip streams with
trailing bytes into `assemblies_repaired/` (D6), and lists the rest as unusable; then rerun 01.

## Running

```bash
MANIFEST=data/test_contigs.txt bash pipeline/run_pipeline.sh    # the default stages on a list of runs
STAGES="03 04" MANIFEST=my_runs.txt bash pipeline/run_pipeline.sh   # some stages
STAGES="04b 04c 04d 06" bash pipeline/run_pipeline.sh           # the database comparisons and the fungal review
THREADS=32 bash pipeline/run_pipeline.sh                        # threads per tool call (default in config/resources.sh)
bash pipeline/03_metaeuk.sh                                     # one stage alone
```

Without `MANIFEST`, the run covers `data/contigs_included.txt` (rewritten from `data/sample_type_inclusion.csv` at
the start). Stages run in order, each over every assembly of the manifest, and the run stops at the first error. A
stage recomputes its outputs every time it runs, so rerun a stage, and the stages after it, to update results.

Outputs go to `output/<stage>/<run>/` (taxonomy: `output/04_taxonomy/<database>/<run>/`), with the same file names
and formats as the published run, and summary tables to `results/`. Assemblies with nothing to process are recorded,
not failed: `status.tsv` with empty outputs when no contig reaches 5 kb (D8), or when EukRep calls no contig
eukaryotic. The figures (`figures/`) run the same way, e.g. `bash figures/site_map.sh`.

## Hardware

Memory each stage was given, or peaked at, on the full run with the settings in `config/`. The UniProtKB stages load
the whole database for every assembly (~7 min), so their memory does not depend on the assembly's size.

| Stage | Threads used | Memory | Notes |
|---|---|---|---|
| 01, 02 | 1 | < 16 GB | seconds to minutes per assembly |
| 03 MetaEuk | 32 | ~450 GB | `METAEUK_SPLIT_MEMORY_LIMIT=380G` |
| 04, 06 MMseqs2 vs UniProtKB | 16 | ~190 GB | |
| 04b EUKulele | 16 | ~50 GB | |
| 04c, 04d | 16 | ~270 GB, ~180 GB | |
| 05 eggNOG-mapper | 32 | ~160 GB | eggNOG held in memory (`--dbmem`, ~45 GB) |

On a smaller machine, lower `METAEUK_SPLIT_MEMORY_LIMIT` (`config/metaeuk.sh`) and `MMSEQS_SPLIT_MEMORY_LIMIT`
(`config/mmseqs2.sh`): the database is then searched in more splits, more slowly. The split count shifts which
prefilter hits survive (D23), so results can differ slightly from the published run. Disk: UniProtKB ~90 GB
(several hundred GB while building), eggNOG ~48 GB.

## Comparing with the published run

The published run processed assemblies in pools of many assemblies per tool call (D23); this code runs one assembly
per call, and its stage folders have new numbers (DECISIONS D66 maps old to new). File names and formats inside them
are the same and row content is expected to match, but MetaEuk, MMseqs2 and DIAMOND write rows in thread order, so
compare tables after sorting their lines, and compare `.gz` files after decompressing them.
`run_parameters.tsv` records paths and thread counts and differs by design.

## Layout

```
pipeline/   stages 01-06, run_pipeline.sh, lib/ (shared shell)
setup/      one-time steps: environments, databases, run metadata, input repair
figures/    maps, trees and summary figures
mfg/        Python package (python -m mfg.<area>.<module>)
config/     every parameter, threshold, database path and the default thread count
data/       manifests and run metadata (see data/README.md)
envs/       pixi manifests and lock files of the tool environments
results/    figures (SVG + PDF) and summary tables of the published run
```
