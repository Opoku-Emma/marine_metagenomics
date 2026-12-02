# eggNOG-mapper 2.1, dbCAN 12 and MEROPS 12.5 (05_function; D41).
# DIAMOND search at emapper's default sensitivity.
EMAPPER_SEARCH_MODE="diamond"
EMAPPER_SENSMODE="sensitive"
# --tax_scope: the narrowest eggNOG level that fits each hit.
EMAPPER_TAX_SCOPE="auto"
# --go_evidence: only experimental or curated GO terms are transferred.
EMAPPER_GO_EVIDENCE="non-electronic"
# hmmsearch cut-offs as dbCAN sets them: E-value and share of the HMM covered.
DBCAN_E_VALUE=1e-15
DBCAN_MIN_HMM_COVERAGE=0.35
# run_dbcan's overlap rule: of two hits on a protein sharing more than this share of either, the lower i-Evalue (D47).
DBCAN_OVERLAP=0.5
# Best DIAMOND hit under this E-value, as funannotate runs MEROPS.
MEROPS_E_VALUE=1e-5
# DIAMOND mode for MEROPS: funannotate's; the default mode is built for hits above 60% identity (D47).
MEROPS_SENSMODE="sensitive"
