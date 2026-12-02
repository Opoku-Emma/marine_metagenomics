# Reference databases. Paths are relative to the repository root; databases/ is untracked and may be a symlink to a
# large disk. setup/build_uniprotkb.sh and setup/fetch_annotation_dbs.sh fill it (see README).

## === START: UniProtKB === ##
# Swiss-Prot + TrEMBL with taxonomy, shared by 03, 04 and 06 (D15). UniProt serves only the newest release (D26).
UNIPROTKB_DB_DIR="databases/uniprotkb"
UNIPROTKB_DB="databases/uniprotkb/UniProtKB"
UNIPROT_RELEASE="2026_03"
UNIPROT_URL="https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete"
UNIPROT_RELEASE_FILE="databases/uniprotkb/uniprot_release.txt"
## === END: UniProtKB === ##

## === START: NCBI taxonomy === ##
# Names and ranks for the review; the download date is kept in download_date.txt.
TAXDUMP_DIR="databases/ncbi_taxdump"
TAXDUMP_URL="https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
## === END: NCBI taxonomy === ##

## === START: EUKulele === ##
# fungi_mast_mmetsp (MycoCosm, MMETSP, EukProt, MAST SAGs), built outside this repository; used in place (D56).
EUKULELE_DB_DIR="databases/eukulele_fungi_mast_mmetsp"
EUKULELE_REF_FASTA="fungi_mast_mmetsp.fa"
EUKULELE_TAX_TABLE="ProFun_Taxonomy.txt"
EUKULELE_PROTEIN_MAP="ProFun_Map.json"
# EUKulele names the index ref_fasta.strip('.fa'), which drops the leading "f" too; never rename it.
EUKULELE_DIAMOND_DB="diamond/ungi_mast_mmetsp.dmnd"
## === END: EUKulele === ##

## === START: MMseqs2 custom databases === ##
# fungi_mast_mmetsp with NCBI taxids, merged with UniProtKB (04c) and alone (04d); built by setup/ (D57).
COMBINED_DB_DIR="databases/uniprotkb_fungi_mast_mmetsp"
COMBINED_DB="databases/uniprotkb_fungi_mast_mmetsp/UniProtKB_fungi_mast_mmetsp"
CUSTOM_DB_DIR="databases/fungi_mast_mmetsp"
CUSTOM_DB="databases/fungi_mast_mmetsp/fungi_mast_mmetsp"
# PR2 supergroup -> NCBI taxon, the last resort of the source -> taxid mapping (D57).
REFDB_ANCHORS="data/pr2_ncbi_anchors.tsv"
## === END: MMseqs2 custom databases === ##

## === START: Functional annotation (D41) === ##
EGGNOG_DATA_DIR="databases/eggnog"
EGGNOG_DB_VERSION="5.0.2"
# emapper's own downloader host no longer resolves; the same files are served here.
EGGNOG_URL="http://eggnog5.embl.de/download/emapperdb-5.0.2"
# dbCAN 12.0 and MEROPS 12.5, taken from a funannotate2 database folder so the versions stay fixed (README).
DBCAN_HMM="databases/dbcan/dbCAN.hmm"
MEROPS_DMND="databases/merops/merops.dmnd"
# Versions as funannotate-db-info.json records them, written to each run_parameters.tsv (D47).
DBCAN_VERSION="12.0"
MEROPS_VERSION="12.5"
FUNANNOTATE_DB_DIR="databases/funannotate2"
## === END: Functional annotation (D41) === ##
