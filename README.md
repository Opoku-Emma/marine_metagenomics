# Marine fungal genomes

Taxonomic and functional annotation of the eukaryotic content of public marine metagenomes.

I start from one metaSPAdes assembly per SRA run (run IDs in `data/contigs.txt`). Then:

- EukRep sorts the contigs into eukaryotic and prokaryotic.
- MetaEuk predicts proteins on the eukaryotic ones.
- MMseqs2 gives every protein a taxon against UniProtKB, and I flag the fungal ones.
- eggNOG-mapper, dbCAN and MEROPS give every protein a function.

## What the pipeline does

| Stage | What it does | Tools |
|---|---|---|
| 01 | Checks that each assembly can be read and counts its contigs | seqkit |
| 02 | Classifies every contig of 5 kb or longer as eukaryotic or prokaryotic | EukRep |
| 03 | Predicts proteins on the eukaryotic contigs | MetaEuk + UniProtKB |
| 04 | Assigns each protein a taxon and a group (Eukaryotes, Bacteria, Archaea, Viruses), and flags fungal proteins | MMseqs2 + UniProtKB |
| 04b-04d\* | Reruns the taxonomy against other reference databases, to compare | EUKulele, MMseqs2 |
| 05 | Annotates the function of each protein | eggNOG-mapper, dbCAN, MEROPS |
| 06\* | Reviews the evidence behind each fungal call and draws the taxonomy trees | MMseqs2, ggtree |

\* These run only when you ask for them by name (step 7). A plain run does 01 to 05.

If you want to see the exact tool call behind each stage on a single sample, read
[docs/pipeline_at_a_glance.sh](docs/pipeline_at_a_glance.sh). Every parameter lives in `config/`.

## What you need

- **[pixi](https://pixi.sh)**, which installs every tool at the exact version I used.

The assemblies and the reference databases are already in place (steps 3 and 4), so you do not need to download
or build anything large.

## Step 1. Go to my project folder

It holds the code together with the assemblies, the
pre-built databases and the installed environments, which are too large to go in the GitHub repository:

```bash
cd /sciclone/scr10/eopoku/PhD/projects/marine_metagenomics_v1
mkdir -p logs/slurm          # every job writes its log here; Slurm cannot start a job's log without this folder
```

Everything that computes runs as a Slurm job on the `gz` partition, because the login nodes are not for computing.
Each script you submit, the pipeline's `slurm/run_pipeline.sbatch` and the `figures/` and `setup/` scripts, carries
its own CPU, memory and time request in its `#SBATCH` lines. Submit from this folder: `sbatch <script>` prints a
job ID, and the job writes `logs/slurm/<script name>_<jobid>.out` and `.err`.

The code alone is also on GitHub ([Opoku-Emma/marine_metagenomics](https://github.com/Opoku-Emma/marine_metagenomics)), but a fresh clone has no data, so it cannot run as is.

## Step 2. Install pixi and the tool environments

```bash
curl -fsSL https://pixi.sh/install.sh | sh    # installs pixi into ~/.pixi; open a new shell afterwards
pixi --version                                 # check that it worked

sbatch setup/install_envs.sh
```

Each tool has its own environment in `envs/<tool>/`, pinned by a `pixi.lock` file, so you get the same versions I
used. `install_envs.sh` installs all of them plus the Python environment for my own code (`pixi.toml` at the top).
They are already installed here, so the script only confirms they match their lock files and finishes quickly.

## Step 3. Check the reference databases

I have already built every database the pipeline uses, in `databases/`, so you do not need to build them again.
You can check that they are there, and that UniProtKB is the release I used (2026_03):

```bash
ls databases/                                    # dbcan, eggnog, merops, uniprotkb, ... one folder per database
head -1 databases/uniprotkb/uniprot_release.txt  # UniProt Knowledgebase Release 2026_03 consists of:
```

Their paths are listed in `config/databases.sh`. The rest of this step is only for setting the pipeline up on a
new machine, so you can skip to step 4.

<details>
<summary>How I built the databases (only needed on a new machine)</summary>

### UniProtKB (needed by stages 03, 04 and 06)

I used UniProtKB release **2026_03**. UniProt only serves the newest release from its download site, so the build
script stops if the release it finds is not the one written in `config/databases.sh`.

To build the current release, first see which release UniProt is serving now:

```bash
curl -s https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt | head -1
```

Then open `config/databases.sh`, set `UNIPROT_RELEASE` to that release (for example `UNIPROT_RELEASE="2026_05"`),
and build:

```bash
sbatch setup/build_uniprotkb.sh
```

This downloads Swiss-Prot and TrEMBL, builds an MMseqs2 database with NCBI taxonomy from them (about 150 million
sequences, ~90 GB when finished), and downloads the NCBI taxonomy names that stage 06 uses. It takes many hours.
Expect your results from stage 03 onwards to differ somewhat from mine, because the reference proteins changed.

### eggNOG, dbCAN and MEROPS (needed by stage 05)

dbCAN 12.0 and MEROPS 12.5 come from a funannotate2 database folder, so the versions stay fixed. Before running
the script, copy these three files from funannotate2's database folder into `databases/funannotate2/`:
`dbCAN.hmm`, `merops.formatted.fa` and `funannotate-db-info.json`.

```bash
mkdir -p databases/funannotate2
cp /path/to/funannotate2_db/dbCAN.hmm databases/funannotate2/
cp /path/to/funannotate2_db/merops.formatted.fa databases/funannotate2/
cp /path/to/funannotate2_db/funannotate-db-info.json databases/funannotate2/

sbatch setup/fetch_annotation_dbs.sh
```

The script downloads eggNOG 5.0.2 (~48 GB), checks the version, and builds the MEROPS DIAMOND database with the
DIAMOND of my eggNOG environment, so the format matches.

### The comparison databases (only for stages 04b-04d)

Stages 04b-04d compare my UniProtKB calls with a custom marine-eukaryote protein database, `fungi_mast_mmetsp`
(MycoCosm genomes, MMETSP transcriptomes, EukProt and MAST single-cell genomes). Put it in
`databases/eukulele_fungi_mast_mmetsp/`, then build its MMseqs2 versions:

```bash
sbatch setup/map_custom_taxids.sh          # matches every source in the database to an NCBI taxon
# when it has finished and you have checked the mapping:
sbatch setup/build_custom_mmseqs_dbs.sh    # builds the database alone (04d) and merged with UniProtKB (04c)
```

You can skip this whole section if you only want the default run.

</details>

## Step 4. Check the assemblies

The assemblies are already in place: `assemblies` points to the folder that holds them, one folder per run with a
gzipped FASTA inside, `assemblies/<run>/<run>_contigs.fasta.gz`. To check:

```bash
ls assemblies/SRR6344684/                      # SRR6344684_contigs.fasta.gz, plus its coverage table and SPAdes log
```

## Step 5. A quick test run

Start with three small assemblies. They are the ones I used to check the code, and the second one is a useful edge
case: it has no contig of 5 kb or longer, so there is nothing to classify. The pipeline records that in a
`status.tsv` file and moves on; it is not an error.

The login nodes are not for computing, so every run goes through Slurm. `slurm/run_pipeline.sbatch` asks for one
node on the `gz` partition with 32 CPUs and 500 GB of memory, which is enough for MetaEuk (see
[Hardware](#hardware)), for up to 48 hours, and runs `pipeline/run_pipeline.sh` on it. Submit it from this folder:

```bash
head -n 3 data/test_contigs.txt > my_test_runs.txt
cat my_test_runs.txt                           # SRR6344684, SRR6344727, SRR12479647

MANIFEST=my_test_runs.txt sbatch slurm/run_pipeline.sbatch
squeue -u $USER                                # is the job queued (PD) or running (R)?
```

`MANIFEST` is the list of runs to process; the job sees it because `sbatch` passes your settings on to the job.
`sbatch` prints a job ID. The progress goes to `logs/slurm/mfg_pipeline_<jobid>.out` and errors to the matching
`.err`, which is the first place to look if something fails. To follow it while it runs:

```bash
tail -f logs/slurm/mfg_pipeline_<jobid>.out    # Ctrl-C stops watching, not the job
```

All stages on these three assemblies took me a couple of hours on a 16-core node; most of that is loading UniProtKB,
once per assembly per stage. When the job finishes you should have `output/01_inventory/`, `output/02_eukrep/`, ...
with one folder per run inside.

## Step 6. The main run

```bash
MANIFEST=data/contigs_included.txt sbatch slurm/run_pipeline.sbatch
```

`data/contigs_included.txt` is a fixed list of the **50 runs** in my main run, one run ID per line. I chose them from
the sample types I include in the analysis (`include = yes` in `data/sample_type_inclusion.csv`: seawater and the
unreviewed runs), among the smaller two thirds of those assemblies by size. The list never changes, so you process
exactly the runs I did. It is also what the pipeline uses when `MANIFEST` is not set, but I name it here so it is
clear which runs go in.

To run every assembly in the dataset, including the sample types I leave out, use the full list:

```bash
MANIFEST=data/contigs.txt sbatch slurm/run_pipeline.sbatch
```

A few things to know about how it runs:

- Stages run in order, each over every run in the manifest, and the pipeline stops at the first error.
- A stage rewrites its outputs every time it runs. There is no resume: if you change something, rerun that stage
  and the ones after it.
- The job uses as many threads per tool call as it has CPUs (32). For a different number, ask Slurm for it:
  `sbatch --cpus-per-task=16 slurm/run_pipeline.sbatch`.
- The job's time limit is 48 hours, an estimate: I have not timed the 50-run main run yet. Gulf allows at most
  72 hours. If a job stops at its limit, resubmit with the stages it did not finish and the longest limit (an option
  given to `sbatch` overrides the one in the script):

  ```bash
  STAGES="04 05" sbatch --time=72:00:00 slurm/run_pipeline.sbatch
  ```

On another Slurm cluster, change `--partition` in `slurm/run_pipeline.sbatch`, its only line specific to Sciclone.

## Step 7. Run only some stages

`STAGES` picks which stages run. They always run in pipeline order, whatever order you write them in.

```bash
STAGES="03" sbatch slurm/run_pipeline.sbatch                                # one stage alone
STAGES="03 04" sbatch slurm/run_pipeline.sbatch                             # protein prediction and taxonomy
STAGES="04b 04c 04d" sbatch slurm/run_pipeline.sbatch                       # the database comparisons
STAGES="06" sbatch slurm/run_pipeline.sbatch                                # the fungal evidence review and trees
STAGES="04 05" MANIFEST=my_test_runs.txt sbatch slurm/run_pipeline.sbatch   # combine with any manifest
```

Stage 06 can redraw its trees without redoing the review:
`STAGES="06" TREES_ONLY=1 sbatch slurm/run_pipeline.sbatch`.

## Step 8. Make the figures

Each figure script writes SVG and PDF files, plus the tables behind them, into `results/<name>/`.

```bash
sbatch figures/pipeline_overview.sh      # the pipeline diagram
sbatch figures/site_map.sh               # world map of sampling sites, plus an interactive HTML map
sbatch figures/dataset_overview.sh       # runs, sites, years and assembly sizes, overall and per ocean basin
sbatch figures/metadata_summary.sh       # sample types, depth, temperature and other metadata

# These need stage 06 first:
sbatch figures/summary_figures.sh        # where the fungal calls are, and the phyla and identities behind them
sbatch figures/ggtree_trees.sh           # the circular taxonomy trees, redrawn in R with ggtree
sbatch figures/manuscript_numbers.sh     # every number quoted in the manuscript, in results/manuscript_numbers.tsv
```

## What you get

Per-run outputs go to `output/<stage>/<run>/` (taxonomy: `output/04_taxonomy/<database>/<run>/`). The main files:

| Folder | Key files |
|---|---|
| `01_inventory/<run>/` | `inventory.tsv`: contig count and lengths |
| `02_eukrep/<run>/eukrep/` | `eukrep_calls.tsv` (one call per contig), `eukaryotes.fasta` (the input to 03) |
| `03_metaeuk/<run>/metaeuk/` | `predicted_proteins.fasta`, `predicted_codons.fasta`, `predicted_genes.gff`, `headers_map.tsv` |
| `04_taxonomy/uniprotkb/<run>/taxonomic_triage/` | `taxonomy_assignments.tsv` (one taxon per protein), `taxonomy_hits.tsv.gz` (the realigned hits, with identity and e-value), `fungal_protein_ids.txt` |
| `05_function/<run>/functional_annotation/` | `eggnog_annotations.tsv`, `cazymes.tsv`, `peptidases.tsv`, `function_summary.tsv` |

Every stage also leaves a `run_parameters.tsv` with the settings and database versions it used. A run with nothing
to process (no contig of 5 kb or longer, or no contig EukRep calls eukaryotic) gets empty outputs and a
`status.tsv` that says why. Summary tables across runs go to `results/`.

`results/` in this repository already holds the tables and figures from my run, so you can compare yours with them.
Tools such as MetaEuk and MMseqs2 write rows in thread order, so sort the rows before comparing two tables.

## When something goes wrong

**Stage 01 rejects some assemblies.** A few of the files have extra bytes after a complete gzip stream. I have
already saved clean copies of the 17 I found into `assemblies_repaired/`, and the stages use those automatically
(the originals are never changed). If 01 still rejects a file, this script repairs what it can and lists the truly
broken ones in `output/01_inventory/unusable_inputs.tsv`, which 01 then skips:

```bash
repair_job=$(sbatch --parsable setup/repair_inputs.sh)          # --parsable: print only the job ID
STAGES="01" sbatch --dependency=afterok:$repair_job slurm/run_pipeline.sbatch   # reruns 01 once the repair succeeded
```

**A stage runs out of memory.** Lower the split-memory limits; the database is then searched in more pieces, which
is slower but uses less memory:

```bash
# in config/metaeuk.sh (stage 03)
METAEUK_SPLIT_MEMORY_LIMIT="380G"     # e.g. "150G"
# in config/mmseqs2.sh (stages 04 and 06)
MMSEQS_SPLIT_MEMORY_LIMIT="380G"      # e.g. "150G"
```

The number of pieces slightly changes which hits survive MMseqs2's first filtering step, so a small share of
taxonomy calls can differ from mine.

**Anything else.** Start from the job's log, `logs/slurm/mfg_pipeline_<jobid>.out`, and its `.err`. It names the
stage and run that failed, and the tool's own error is printed just above.

## Hardware

Threads and memory each stage used, or peaked at, on my full run with the settings in `config/`. The UniProtKB
stages load the whole database for every assembly (~7 min), so their memory does not depend on the assembly's size.

| Stage | Threads | Memory | Notes |
|---|---|---|---|
| 01, 02 | 1 | < 16 GB | seconds to minutes per assembly |
| 03 MetaEuk | 32 | ~450 GB | `METAEUK_SPLIT_MEMORY_LIMIT=380G` |
| 04, 06 MMseqs2 vs UniProtKB | 16 | ~190 GB | |
| 04b EUKulele | 16 | ~50 GB | |
| 04c, 04d | 16 | ~270 GB, ~180 GB | |
| 05 eggNOG-mapper | 32 | ~160 GB | eggNOG held in memory (~45 GB) |

Disk: UniProtKB ~90 GB (several hundred GB while building), eggNOG ~48 GB.

## Rebuilding the run metadata (optional)

The metadata tables in `data/` are already in the repository, and the pipeline does not need you to rebuild them.
If you want to, run these three in this order (the join stops if a table is missing a run).
`--dependency=afterok:<jobid>` holds a job until the one before it has finished without error:

```bash
ena_job=$(sbatch --parsable setup/fetch_sample_metadata.sh)               # dates, coordinates, sequencing details from ENA
map_job=$(sbatch --parsable --dependency=afterok:$ena_job figures/site_map.sh)   # assigns each run to an ocean basin
sbatch --dependency=afterok:$map_job setup/assembly_stats.sh              # assembly size and mapped reads, then the join
```

`setup/assembly_stats.sh` also reads each run's `<run>_coverage.tsv.gz` and `<run>_spades.log.gz`, next to its
contigs. What each column of the joined table means is in [data/joined_metadata_README.md](data/joined_metadata_README.md),
and what every file in `data/` is, in [data/README.md](data/README.md).

## Inputs and manifests

| File | What it lists |
|---|---|
| `data/contigs.txt` | every assembly (5,513 runs) |
| `data/contigs_included.txt` | the main run: a fixed list of 50 runs of the included sample types (step 6) |
| `data/test_contigs.txt` | 100 runs for testing; the first three make the quick test in step 5 |
| `data/sample_type_inclusion.csv` | which sample types the analysis includes; edit `include` to change it |

## Layout

```
pipeline/   stages 01-06 and run_pipeline.sh; lib/ holds the shell code several stages share
slurm/      run_pipeline.sbatch: submits the run as one Slurm job
setup/      one-time steps: environments, databases, run metadata, input repair
figures/    scripts for the maps, trees and summary figures
mfg/        my Python code, called as python -m mfg.<area>.<module>
config/     every parameter, threshold, database path and the default thread count
data/       manifests and run metadata (see data/README.md)
envs/       the pixi manifests and lock files of the tool environments
docs/       pipeline_at_a_glance.sh: each stage's tool call on one sample
results/    figures (SVG + PDF) and summary tables from my run
```

Versions, databases and parameters are described in [METHODS.md](METHODS.md), and the reason behind each method
and threshold in [DECISIONS.md](DECISIONS.md) (the D-numbers you will see in code comments and config).
