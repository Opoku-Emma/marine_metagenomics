#!/usr/bin/env bash
# The pipeline at a glance: the program each stage runs, on one sample, with its real settings.
# A reading aid, not the pipeline: pipeline/NN_*.sh run these for every assembly of a manifest; config/ holds the values.

# Not meant to be run as is. Each step needs its own pixi environment (envs/<tool>/). The heavy steps need ~160-450 GB
# of memory (README, Hardware): 03, 04 and 06 load the 86 GB UniProtKB, 05 holds eggNOG in memory. Values copied
# from config/ on 2026-10-19; if they differ, config/ wins.

## --- Which samples run (D61) --- ##
# The controller keeps only the assemblies whose sample type has include = yes in data/sample_type_inclusion.csv.
# Expect: data/contigs_included.txt, the manifest every stage reads; data/contigs.txt stays the full list.
python -m mfg.metadata.manifest

## --- Example sample and reference databases --- ##
SAMPLE=SRR9860674                    # Vinaros, Spain, 2017: an assembly with many fungal calls (D40)
CONTIGS=assemblies/$SAMPLE/${SAMPLE}_contigs.fasta.gz
DB=databases                                                 # paths as in config/databases.sh
UNIPROTKB=$DB/uniprotkb/UniProtKB                            # UniProtKB 2026_03 with NCBI taxonomy (D15, D26)
EGGNOG=$DB/eggnog                                            # eggNOG 5.0.2
DBCAN=$DB/dbcan/dbCAN.hmm                                    # dbCAN 12.0 HMMs
MEROPS=$DB/merops/merops.dmnd                                # MEROPS 12.5
EUKDB=$DB/eukulele_fungi_mast_mmetsp                         # EUKulele: MycoCosm, MMETSP, EukProt, MAST (D56)


## --- 01 inventory: is the assembly readable, and how big is it? --- ##
# seqkit counts contigs and their lengths. Expect one row: contig count, total bp, min / mean / max length.
# An unreadable file fails here, before any compute is spent on it.
seqkit stats --tabular $CONTIGS > inventory.tsv


## --- 02 EukRep: which contigs look eukaryotic? (D10, D65) --- ##
# k-mer composition with a linear SVM, on contigs >= 5 kb.
# Expect: lists of eukaryotic and prokaryotic contig names; the stage turns them into eukrep_calls.tsv and
# eukaryotes.fasta (every contig EukRep calls eukaryotic: the input to step 03).
awk '/^>/ {if (h && n >= 5000) printf "%s\n%s", h, s; h=$0; s=""; n=0; next} {s = s $0 "\n"; n += length($0)}
     END {if (h && n >= 5000) printf "%s\n%s", h, s}' contigs.fasta > contigs_5kb.fasta
EukRep -i contigs_5kb.fasta -o eukrep/eukaryote_contig_headers.txt --prokarya eukrep/prokaryote_contig_headers.txt \
    --seq_names -m balanced -k 5 --min 5000 --tie euk -ff


## --- 03 MetaEuk: predict proteins on the eukaryotic contigs --- ##
# Homology-based gene prediction (handles introns and fragmented contigs) against UniProtKB. Input set: every contig
# EukRep calls eukaryotic (D34, D65). Loading the database dominates the runtime of a small
# assembly; the published run pooled many assemblies per call for that reason (D23).
# Expect: predicted proteins (.fas), their coding sequences (.codon.fas), gene models (.gff) and a header map.
# Each protein header carries its reference protein, contig, strand, bit score, e-value and exons.
metaeuk easy-predict eukrep/eukaryotes.fasta $UNIPROTKB metaeuk/pool tmp/ \
    -s 4.0 --split-memory-limit 380G --threads 32 --remove-tmp-files 1


## --- 04 MMseqs2 taxonomy: what organism does each protein come from? --- ##
# Lowest-common-ancestor taxonomy of each protein's UniProtKB hits. --alignment-mode 3 is required, or the coverage
# filter silently rejects every hit (D20). The hits are then realigned against OUR proteins, because the alignments
# taxonomy saves describe the reference protein, not ours (D23).
# Expect: one call per protein (taxid, rank, name, lineage); a protein is fungal-flagged when Fungi (taxid 4751) is
# its call or in its lineage. Also the realigned hit table (identity, e-value, coverage per hit).
mmseqs createdb metaeuk/pool.fas query_db
mmseqs taxonomy query_db $UNIPROTKB taxonomy_result tmp/ --tax-lineage 2 -e 1e-5 -c 0.50 --cov-mode 2 \
    --alignment-mode 3 --tax-output-mode 2 --split-memory-limit 380G --threads 16
mmseqs createtsv query_db taxonomy_result taxonomy_assignments.tsv --threads 16
mmseqs align query_db $UNIPROTKB taxonomy_result_aln hits_realigned --alignment-mode 3 -e inf --min-seq-id 0 -c 0 \
    --max-accept 1000000 --threads 16
mmseqs convertalis query_db $UNIPROTKB hits_realigned taxonomy_hits.tsv \
    --format-output query,target,evalue,bits,fident,alnlen,qcov,tcov,taxid --threads 16
awk -F'\t' '$2 == 4751 || $NF ~ /(^|;)4751(;|$)/ {print $1}' taxonomy_assignments.tsv > fungal_protein_ids.txt


## --- 04b EUKulele: does a marine-eukaryote database agree? (runs only when named, D62) --- ##
# A second opinion on 04, never the flag: DIAMOND against MycoCosm genomes, MMETSP transcriptomes, EukProt and MAST
# single cells, then EUKulele's identity-cutoff consensus per protein. Run from its own folder (it writes free.csv).
# Expect: pool-estimated-taxonomy.out (level, lineage, max_score per protein with hits); 04b fills in unhit proteins
# as no_hit and calls a protein fungal when its lineage is Opisthokonta;<one of 18 fungal divisions>.
mkdir -p sample && ln -s ../metaeuk/pool.fas sample/pool.faa
EUKulele all -m mets --p_ext .faa -s sample -o eukulele --reference_dir $EUKDB --ref_fasta fungi_mast_mmetsp.fa \
    --tax_table ProFun_Taxonomy.txt --protein_map ProFun_Map.json --alignment_choice diamond --filter_metric evalue \
    --consensus_cutoff 0.75 --cutoff_file default_in_static --CPUs 16 --scratch scratch --no_busco


## --- 04c / 04d MMseqs2 taxonomy against the custom databases (comparisons; only when named, D62) --- ##
# 04 itself, rerun with TAXONOMY_SET: UniProtKB + fungi_mast_mmetsp (04c) or fungi_mast_mmetsp alone (04d),
# whose proteins carry NCBI taxids mapped from the PR2-style table (results/refdb/source_taxids.tsv; D57).
COMBINED=$DB/mmseqs2/databases/uniprotkb_fungi_mast_mmetsp/UniProtKB_fungi_mast_mmetsp
CUSTOM=$DB/mmseqs2/databases/fungi_mast_mmetsp/fungi_mast_mmetsp
mmseqs taxonomy query_db $COMBINED taxonomy_result tmp/ --tax-lineage 2 -e 1e-5 -c 0.50 --cov-mode 2 \
    --alignment-mode 3 --tax-output-mode 2 --split-memory-limit 380G --threads 16   # then 04's createtsv/align/convertalis


## --- 05 functional annotation: what do the eukaryotic proteins do? --- ##
# Three searches on every MetaEuk protein (not only fungal ones, so a change to the fungal flag needs no rerun; D41):
#   eggNOG-mapper: orthology-based KEGG KO and pathways, GO, EC, COG category, CAZy and Pfam names;
#   hmmsearch vs dbCAN: carbohydrate-active enzyme (CAZyme) families, kept at E < 1e-15 and HMM coverage > 0.35,
#     overlapping hits then resolved by run_dbcan's rule in the join (D47);
#   DIAMOND vs MEROPS (--sensitive, as funannotate): peptidase and inhibitor families, best hit at E < 1e-5,
#     with lengths and coordinates so a coverage filter can be set later (D47).
# Expect: one row per protein in function_summary.tsv joining all three (mfg/function/summary.py).
emapper.py -i metaeuk/pool.fas --itype proteins -m diamond --sensmode sensitive --tax_scope auto \
    --go_evidence non-electronic --data_dir $EGGNOG --dbmem --cpu 32 --output_dir function/ -o eggnog --override
hmmsearch --cpu 1 --noali -o /dev/null --domtblout cazymes.domtbl -E 1e-15 --domE 1e-15 \
    -Z "$(grep -c '^NAME' $DBCAN)" --domZ "$(grep -c '^NAME' $DBCAN)" $DBCAN metaeuk/pool.fas
diamond blastp --sensitive -d $MEROPS -q metaeuk/pool.fas -o merops.tsv --evalue 1e-5 --max-target-seqs 1 \
    --outfmt 6 qseqid sseqid stitle pident length evalue bitscore qlen slen qstart qend sstart send --threads 32


## --- 06 review: how well supported is each fungal call? (runs only when named, D62) --- ##
# A second, wider search of the fungal-flagged proteins (same thresholds, up to 300 hits instead of 30), so
# non-fungal alternatives show (D22). Then a Python review marks each call "supported" or "weak" from six cautions:
# short protein, weak MetaEuk hit, mostly non-fungal contig, non-fungal MetaEuk reference, single database hit,
# mostly non-fungal second-search hits (D28). Nothing is removed.
# Expect: fungal_call_evidence_all.tsv (one row per fungal call with its verdict and evidence) and taxonomy
# trees (NCBI classification of the calls, circular) over all assemblies, the fungal calls also cut at
# phylum and at class (D55).
mmseqs createdb fungal_queries.fasta fungal_db
mmseqs search fungal_db $UNIPROTKB search_result tmp/ -e 1e-5 -c 0.50 --cov-mode 2 --alignment-mode 3 -s 2.0 \
    --max-seqs 300 --max-accept 300 --split-memory-limit 380G --threads 16
mmseqs convertalis fungal_db $UNIPROTKB search_result search_hits.tsv \
    --format-output query,target,evalue,bits,fident,alnlen,qcov,tcov,taxid --threads 16
python -m mfg.triage.review
