#!/bin/sh
cd ${VEP_DIR:?}/in
export PERL5LIB=${VEP_DIR:?}/ensembl-vep/modules:${VEP_DIR:?}/ensembl/modules:${VEP_DIR:?}/ensembl-variation/modules:${VEP_DIR:?}/ensembl-io/modules:${VEP_DIR:?}/ensembl-funcgen/modules
in=$1; out=$2
perl ${VEP_DIR:?}/ensembl-vep/vep -i $in --gtf g39.chr21.gtf.gz --fasta chr21.fa --vcf -o $out.tmp --force_overwrite --no_stats --hgvs --numbers --minimal --allele_number --variant_class --fork 4 --buffer_size 5000 --fields "Allele,Consequence,IMPACT,SYMBOL,Gene,Feature_type,Feature,BIOTYPE,EXON,INTRON,HGVSc,HGVSp,cDNA_position,CDS_position,Protein_position,Amino_acids,Codons,ALLELE_NUM,DISTANCE,STRAND,FLAGS,VARIANT_CLASS" > $out.log 2>&1 && mv $out.tmp $out
