#!/bin/sh
# VEP 116.3 aus den GitHub-Quellen, Zweig release/116:
#   ensembl-vep cd02243, ensembl 0d85231, ensembl-variation 75b2304,
#   ensembl-io 6afb5dc, ensembl-funcgen 90049ea.
# VEP_DIR enthält diese Checkouts und in/ mit Eingabe, g39.chr21.gtf.gz
# (GENCODE 39, nur chr21, sortiert, bgzip+tabix) und chr21.fa.
cd ${VEP_DIR:?}/in
export PERL5LIB=${VEP_DIR:?}/ensembl-vep/modules:${VEP_DIR:?}/ensembl/modules:${VEP_DIR:?}/ensembl-variation/modules:${VEP_DIR:?}/ensembl-io/modules:${VEP_DIR:?}/ensembl-funcgen/modules
in=$1; out=$2
perl ${VEP_DIR:?}/ensembl-vep/vep -i $in --gtf g39.chr21.gtf.gz --fasta chr21.fa --vcf -o $out.tmp --force_overwrite --no_stats --hgvs --numbers --minimal --allele_number --variant_class --fork 4 --buffer_size 5000 --fields "Allele,Consequence,IMPACT,SYMBOL,Gene,Feature_type,Feature,BIOTYPE,EXON,INTRON,HGVSc,HGVSp,cDNA_position,CDS_position,Protein_position,Amino_acids,Codons,ALLELE_NUM,DISTANCE,STRAND,FLAGS,VARIANT_CLASS" > $out.log 2>&1 && mv $out.tmp $out
