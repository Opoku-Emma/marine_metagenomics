# EUKulele 2.1.2: second-opinion taxonomy of 03's proteins against the fungi_mast_mmetsp database (04b; D56).

## === START: EUKulele run === ##
# -m: metatranscriptome mode, which takes protein FASTA as is (no TransDecoder, no binning).
EUKULELE_MODE="mets"
# --alignment_choice: DIAMOND blastp -e 1e-5 -k 100 -b3.0 (fixed inside EUKulele).
EUKULELE_ALIGNER="diamond"
# --filter_metric: EUKulele's default.
EUKULELE_FILTER_METRIC="evalue"
# --consensus_cutoff: EUKulele's default share of hits that must agree at a level.
EUKULELE_CONSENSUS_CUTOFF=0.75
# --cutoff_file: EUKulele's own percent-identity cutoffs (species 95 ... supergroup 15).
EUKULELE_CUTOFF_FILE="default_in_static"
## === END: EUKulele run === ##

## === START: Fungal rule === ##
# Fungal when the call's supergroup is this and its division is listed; checked against NCBI by mfg.eukulele.divisions.
EUKULELE_FUNGAL_SUPERGROUP="Opisthokonta"
EUKULELE_FUNGAL_DIVISIONS="Ascomycota,Basidiomycota,Mortierellomycota,Mucoromycota,Microsporidia,Chytridiomycota,Glomeromycota,Neocallimastigomycota,Kickxellomycota,Zoopagomycota,Entomophthoromycota,Blastocladiomycota,Rozellomycota,Monoblepharomycota,Basidiobolomycota,Aphelidiomycota,Olpidiomycota,Calcarisporiellomycota"
## === END: Fungal rule === ##
