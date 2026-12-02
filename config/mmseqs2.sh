# MMseqs2 18: database build, taxonomy (04, 04c, 04d), second search (06).

## === START: Database build === ##
# createdb --gpu: never 1, the GPU layout is unreadable by MetaEuk 7 (D16).
MMSEQS_CREATEDB_GPU=0
## === END: Database build === ##

## === START: Taxonomy and second search === ##
# -e: drops weak matches before the LCA.
MMSEQS_E_VALUE=1e-5
# -c: the alignment must cover at least half of our protein.
MMSEQS_MIN_QUERY_COVERAGE=0.50
# --cov-mode: 2 = coverage of the query.
MMSEQS_COVERAGE_MODE=2
# --alignment-mode: the default (1) never computes coverage, so every protein comes out unclassified (D20).
MMSEQS_ALIGNMENT_MODE=3
# --split-memory-limit: sets the split count, not a memory reservation; changing it shifts prefilter hits (D23).
MMSEQS_SPLIT_MEMORY_LIMIT="380G"
# convertalis --format-output of the hit tables; 06_review reads these columns by name.
MMSEQS_HIT_COLUMNS="query,target,evalue,bits,fident,alnlen,qcov,tcov,taxid"
# --tax-lineage: 2 = the lineage as taxids.
MMSEQS_TAX_LINEAGE=2
# --tax-output-mode for 04: 2 = the call plus its alignments, which 04 realigns (D23).
MMSEQS_TAX_OUTPUT_MODE=2
## === END: Taxonomy and second search === ##

## === START: Realignment of 04's hits === ##
# mmseqs align of our proteins against the LCA's hits keeps every hit: no cut of any kind (D23).
MMSEQS_REALIGN_E_VALUE="inf"
MMSEQS_REALIGN_MIN_SEQ_ID=0
MMSEQS_REALIGN_MIN_COVERAGE=0
MMSEQS_REALIGN_MAX_ACCEPT=1000000
## === END: Realignment of 04's hits === ##

## === START: Second search of the fungal calls === ##
# taxonomy's own sensitivity, but 300 hits instead of 30 so non-fungal alternatives show (D22).
MMSEQS_FUNGAL_SEARCH_SENSITIVITY=2.0
MMSEQS_FUNGAL_SEARCH_MAX_SEQS=300
MMSEQS_FUNGAL_SEARCH_MAX_ACCEPT=300
## === END: Second search of the fungal calls === ##
