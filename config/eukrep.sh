# EukRep 0.6.7 (02_eukrep); --min is MIN_CONTIG_LENGTH (pipeline.sh).
# -m: EukRep's default model (D10).
EUKREP_MODE="balanced"
# -k: the shipped models are 5-mer.
EUKREP_KMER_LEN=5
# --tie: contigs whose chunks split evenly go to eukaryote (EukRep's default).
EUKREP_TIE_RULE="euk"
