# Run-wide settings read by several stages. Plain NAME=value lines; reasons in DECISIONS.md.
# Shortest contig EukRep scores (bp); assemblies with none are unclassifiable (D7, D8).
MIN_CONTIG_LENGTH=5000
# NCBI Fungi: a protein is fungal-flagged when this taxon is its call or in its lineage.
FUNGAL_TAXID=4751
# Input assemblies: <ASSEMBLY_ROOT>/<run>/<run>_contigs.fasta.gz, one run ID per manifest line (README, Inputs).
ASSEMBLY_ROOT="assemblies"
# Clean copies written by setup/repair_inputs.sh; used in place of the original when present (D6).
REPAIRED_ROOT="assemblies_repaired"
