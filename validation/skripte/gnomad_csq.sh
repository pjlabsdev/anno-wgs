#!/bin/sh
# gnomAD 4.1 Exome je Chromosom streamen: CHROM POS REF ALT vep-CSQ
c=$1
curl -s --retry 5 https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.$c.vcf.bgz | gzip -dc | awk -F'\t' 'BEGIN{OFS="\t"} /^#/{next} {n=split($8,a,";"); v=""; for(i=1;i<=n;i++) if (substr(a[i],1,4)=="vep=") {v=substr(a[i],5); break} print $1,$2,$4,$5,v}' | gzip -c > ${ZIEL:-.}/ex${c#chr}.vep.tsv.gz.tmp && mv ${ZIEL:-.}/ex${c#chr}.vep.tsv.gz.tmp ${ZIEL:-.}/ex${c#chr}.vep.tsv.gz
