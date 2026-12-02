# 06_review: a fungal call that trips any caution is "weak" for a person to check; nothing is removed (D22, D28).

## === START: Cautions === ##
# Short protein: few residues to tell close lineages apart.
REVIEW_MIN_PROTEIN_AA=100
# Weak MetaEuk hit: 04's e-value applied to MetaEuk's gene-prediction hit.
REVIEW_MAX_METAEUK_EVALUE=1e-5
# Contig mostly non-fungal: fungal share of the contig's classified proteins...
REVIEW_MIN_CONTIG_FUNGAL_FRACTION=0.5
# ...judged only when the contig has at least this many classified proteins.
REVIEW_MIN_CONTIG_CLASSIFIED_PROTEINS=2
# Most second-search hits not fungal (D22).
REVIEW_MIN_FUNGAL_HIT_FRACTION=0.5
# Call rests on fewer database hits than this (D28).
REVIEW_MIN_TAXONOMY_HITS=2
## === END: Cautions === ##

## === START: Trees === ##
# Extra fungal trees cut at these ranks, comma-separated; empty for none (D55).
REVIEW_FUNGAL_TREE_CUTS="phylum,class"
# Clades with fewer proteins fold into "other <parent>".
REVIEW_MIN_TREE_LEAF_PROTEINS=3
## === END: Trees === ##
