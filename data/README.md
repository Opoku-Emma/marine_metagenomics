# data/

Pipeline manifests and per-run metadata. Paths are defined in `mfg/common/paths.py`.

| File | Contents | Made by |
|---|---|---|
| `contigs.txt` | Every assembly's run ID, one per line; each resolves to `<ASSEMBLY_ROOT>/<run>/<run>_contigs.fasta.gz` (`config/pipeline.sh`) | setup |
| `contigs_included.txt` | The pipeline's manifest: the lines of `contigs.txt` whose sample type has `include` = yes (D61) | `mfg.metadata.manifest`, rerun by `pipeline/run_pipeline.sh` at every start |
| `test_contigs.txt` | 100 runs for a test run (`MANIFEST=data/test_contigs.txt`) | `mfg.metadata.manifest --sample` |
| `srr_accessions.txt` | Run accessions in the pipeline's input set | setup |
| `sample_metadata.csv` | ENA coordinates, dates and sequencing metadata, one row per pipeline run (5,514) | `setup/fetch_sample_metadata.py` |
| `sample_context/` | Normalised depth, date, temperature and ML-inclusion flags per run (D46) | `mfg.metadata.sample_context` |
| `cleaned_metadata.RDS` | Curated per-run metadata from R (environment, material, location, continent, notes), 5,609 runs | R, [gzahn/Marine_Fungi_SRA](https://github.com/gzahn/Marine_Fungi_SRA/blob/main/metadata/cleaned_metadata.RDS) (downloaded 2026-10-20) |
| `joined_metadata.csv` | `cleaned_metadata.RDS` inner-joined to `sample_metadata.csv` on `run_accession` + `sample_accession`, 5,514 runs; shared columns suffixed `_cleaned` / `_ena`; `region` and `basin` from `results/site_map/run_basins.csv` (D50; empty without ENA coordinates); `contig_count`, `assembly_bp`, `mapped_reads`, `spades_read_pairs`, `mapped_fraction_raw` and `mapped_fraction_trimmed` from `results/assembly_stats/assembly_stats.tsv` (D59); `sample_type` from `sample_types.tsv` and `analysis_include` from `sample_type_inclusion.csv` (D60) | `mfg.metadata.join` |
| `sample_types.tsv` | Each run's sample type, the basis for it and the record or DOI it rests on (D60) | the metadata hand-off of 2026-11-12 (`filled_metadata.csv`); its code is not in this repository yet |
| `filled_metadata.csv` | The metadata hand-off of 2026-11-12: sample types, filled depth and temperature, and satellite values per run; read by `figures/metadata_summary.sh` | outside this repository; its code is not here yet |
| `sample_type_inclusion.csv` | One row per sample type: its run count and `include` (yes/no). Edit `include` to change which runs the pipeline processes (D61) and, after rerunning the join, which have `analysis_include` true (D60) | by hand; the tests check the run counts |
| `joined_metadata_README.md` | What each column of `joined_metadata.csv` means and how it was calculated, in column order | by hand; `tests/test_metadata.py` checks it against the CSV header |
| `NOTES.md` | Observations about the data worth keeping, with the date and the files they rest on | by hand |
| `excluded_from_analysis.csv` | The 95 runs in `cleaned_metadata.RDS` with no match in `sample_metadata.csv`, in the RDS columns | `mfg.metadata.join` |

## Excluded runs

The 95 runs in `excluded_from_analysis.csv` are in neither `srr_accessions.txt` nor `contigs.txt`. They were never
in the pipeline's input set, so they have no assemblies or proteins, and they are left out of every
analysis. They come from 36 BioProjects. Many share a BioSample with other runs, and many are flagged `check` or `oil`
in `notes`. The reason each one was left out of the input set is not recorded here.

Regenerate both joined files with `bash setup/assembly_stats.sh`, which rebuilds the assembly statistics and then
runs `mfg.metadata.join` (after editing `sample_type_inclusion.csv`, `pixi run python -m mfg.metadata.join` is
enough), after `figures/site_map.sh` has written `results/site_map/run_basins.csv` (the join stops if
either table is missing a run, or the basin table has other coordinates).
