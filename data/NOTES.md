# Notes on the data

Observations worth keeping, each with its date and the files it rests on. Decisions and their reasons go in
`DECISIONS.md`, not here.

## Assembly size and mapped reads by sample type (2026-11-12)

From the assembly columns of `joined_metadata.csv` (D59; columns explained in `joined_metadata_README.md`). The
sample types are not in this repository yet: they come from the classification of every run by public records and
papers, done outside the pipeline (`data/filled_metadata.csv`, the metadata hand-off of 2026-11-12).

Median (5th-95th percentile) over runs:

| Sample type | Runs | Assembly (Mbp) | Mapped fraction of raw reads |
|---|---:|---|---|
| Confirmed seawater | 1,592 | 41.8 (4.8-623) | 0.23 (0.09-0.76) |
| Unreviewed | 1,607 | 92.7 (9.0-571) | 0.30 (0.09-0.78) |
| Fosmid clone library | 1,046 | 4.1 (0.06-4.6) | 0.92 (0.82-0.97) |
| Enrichment or experiment | 807 | 13.1 (0.5-135) | 0.35 (0.02-0.77) |

- The fosmid libraries stand out: tiny assemblies with nearly all reads mapping. This supports classifying them
  as clone libraries and not community metagenomes.
- In a typical confirmed seawater run, under a quarter of the reads map back to contigs, so abundance from the
  coverage tables describes only the assembled part of a sample.

### Outliers among the 1,592 confirmed seawater runs

- **Almost nothing assembled:** 20 runs are under 1 Mbp and 24 have fewer than 1,000 contigs. Sixteen and eighteen
  of them are the lane-level Gulf of Mexico runs (PRJNA420897); the rest are Bio-GO-SHIP (PRJNA656268) and one
  PRJNA853328 run.
- **Under 5% of reads mapping:** 27 runs, mostly PRJNA420897 (16) and Bio-GO-SHIP (9).
- **Over 90% of reads mapping:** SRR8862232 (PRJNA518180) and SRR8862233 (PRJNA518179), at about 0.92 with 200-240
  Mbp assemblies. Worth checking as possible low-complexity or non-community samples.
- **Trimmed pairs under half of ENA's read count:** the three whole-genome-amplified PRJEB50838 runs (ERR9287633,
  ERR9287634, ERR9287635), so `mapped_fraction_raw` is unreliable for them.
- **No usable FASTA:** 7 runs are among the unusable inputs (D6), so they have mapped reads but no contig count.

No run has been filtered out on these grounds.

## The analysis set (2026-11-12)

`analysis_include` in `joined_metadata.csv` is set per sample type from `sample_type_inclusion.csv` (D60). As of
2026-11-12 it keeps 3,289 of 5,514 runs:

| Sample type | Runs | Included |
|---|---:|---|
| Unreviewed | 1,607 | yes |
| Seawater metagenome | 1,592 | yes |
| Estuarine water | 90 | yes |
| Fosmid clone library | 1,046 | no |
| Enrichment or experiment | 807 | no |
| Virome | 213 | no |
| Host or surface associated | 38 | no |
| Culture | 35 | no |
| Sediment | 26 | no |
| Methods test (microvolume) | 24 | no |
| Subseafloor fluid | 24 | no |
| Processed seawater | 12 | no |

- No quality filter is applied. Among the 1,592 confirmed seawater runs alone, 7 have no usable FASTA, 32 are
  amplified libraries, 17 have under 1 million read pairs and 31 are extra runs of a sample already represented.
- `ml_include` in the former `sample_context/sample_context.tsv` (D46, retired in D71) was a different, older rule
  and disagreed on 327 runs.
