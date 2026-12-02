# Columns of joined_metadata.csv

One row per run (5,514). Columns are listed in file order. How the file is made: `README.md`.

---
run_accession:
The SRA/ENA run accession. One row per run; the key every other table joins on.

bio_project:
The BioProject accession the run belongs to.

sample_accession:
The BioSample accession of the sample the run was sequenced from. Several runs can share one sample.

experiment:
The SRA experiment accession (the library) of the run.

sra_study:
The SRA study accession of the run.

geo_loc_name_country_continent:
Continent of the sampling location, from the curated R metadata.

isolation_source:
What the sample was isolated from, as the submitter deposited it.

host:
Host organism as deposited. Empty for free-living samples.

depth_cleaned:
Sampling depth from the curated R metadata (its `depth` column).

environment:
Environment label from the curated R metadata (biome and feature).

material:
Sampled material from the curated R metadata, for example water.

location_cleaned:
Location class from the curated R metadata (its `location` column), for example oceanic.

notes:
Flags added during curation in R, for example check or oil.

lat:
Latitude in decimal degrees from ENA, north positive. Empty where ENA has no coordinates. The curated R metadata's
latitude was identical on every run and is not kept (D72).

lon:
Longitude in decimal degrees from ENA, east positive. Empty where ENA has no coordinates. The curated R metadata's
longitude was identical on every run and is not kept (D72).

country:
Country and locality from ENA, as deposited.

location_ena:
The ENA coordinates as text (ENA's `location` field).

collection_date:
Collection date from ENA, as deposited: a year, a year and month, a full date, or `missing`.

depth_ena:
Sampling depth from ENA as deposited (ENA's `depth` field). Free text, not cleaned.

instrument_platform:
Sequencing platform from ENA.

instrument_model:
Sequencer model from ENA.

library_strategy:
Library strategy the submitter declared, for example WGS.

library_source:
Library source the submitter declared, for example METAGENOMIC.

library_layout:
PAIRED or SINGLE.

read_count:
Number of spots in the run, from ENA. For a paired run one spot is one read pair.

base_count:
Number of bases in the run, from ENA.

region:
Ocean region (one of eight) assigned from the ENA coordinates by the site map. Empty without coordinates.

basin:
Ocean basin (one of six) assigned from the ENA coordinates by the site map. Empty without coordinates.

contig_count:
Contigs in the FASTA the pipeline ran on. Contigs are >= 800 bp. Empty for 22 runs with no usable FASTA.

assembly_bp:
Total length of those contigs in bp. Empty for the same 22 runs.

mapped_reads:
Reads that map back to the run's contigs: the `mapped_reads` column of the run's coverage table, summed over all contigs. Counts single reads, not pairs.

spades_read_pairs:
Trimmed read pairs that went into the metaSPAdes assembly, read from the run's SPAdes log.

mapped_fraction_raw:
Share of the run's raw reads that map back to its contigs: mapped_reads / (2 x read_count) for a paired run, mapped_reads / read_count for a single-end run. Can exceed 1.

mapped_fraction_trimmed:
Share of the trimmed reads that map back to the contigs: mapped_reads / (2 x spades_read_pairs). Can exceed 1.

sample_type:
What kind of sample the run is, decided from its public records and papers (basis and source per run in `filled_metadata.csv`). `unreviewed` means no rule matched yet; most of those are large ocean surveys.

analysis_include:
True if the run stays in the analysis: its sample type has `include` = yes in `sample_type_inclusion.csv`. No quality filter is applied.

---
