# GRCh37

anno-wgs recognises the build by the lengths of the main chromosomes in the reference (`.fai`) and in the VCF header (`##contig`). GRCh38 and GRCh37 (b37, hs37d5, hg19) are accepted; another build, mixed contigs or VCF and reference on different builds end with [NW-E016](../fehler.md). The build found is the decision `build` in the [run log](../formate/protokoll.md).

## What is different on GRCh37

| Part | GRCh37 |
|---|---|
| Transcripts | GENCODE v19 (the same transcripts as VEP for GRCh37), in the pack folder next to the GRCh38 file |
| CSQ, HGVSc, HGVSp | computed on GRCh37, as on GRCh38 |
| HGVSg | RefSeq accessions of GRCh37 (`NC_000001.10` …, `NC_000023.10`, `NC_000024.9`), MT `NC_012920.1` |
| gnomAD, ClinVar, rsIDs | the same GRCh38 packs; each allele is transferred to GRCh38 for this with the chain `grch37_to_grch38.over.chain.gz` |
| Output | coordinates, REF and ALT stay on GRCh37; only the values looked up come from GRCh38 |

Chromosomes are called `1`…`22`, `X`, `Y`, `MT` in b37 and `chr1`…`chrM` in GENCODE; anno-wgs matches the names. The hg19 chrM (16,571 bp) is not the rCRS: variants on it get no transcripts and no HGVSg.

## Transfer to GRCh38

An allele is transferred only if it lies fully in one block of the chain without gaps, on a main chromosome. For indels the whole repeat in which the gap can move must lie in this block; otherwise GRCh38 may have another number of repeats there, and the same variant would have another name. On the minus strand the indel is moved to the right, reversed and left-aligned again on GRCh38. Pseudoautosomal regions of chrY are looked up on chrX, as in gnomAD and ClinVar.

Alleles that are not transferred get no gnomAD, ClinVar and rsID values; their number is in the run log (`lift_no_chain`, `lift_block_boundary`, `lift_alt_only`). `ANNO_LIFT_WIEDERHOLUNG=0` turns the check of the repeat off.

## Check

`anno-wgs-validate liftover` transfers every ClinVar variant from GRCh37 (ClinVar 2018-10-28) and compares it with the same VariationID in ClinVar GRCh38 (2025-05-04): 422,272 of 422,354 equal, 53 different, 29 not transferred. The 53 are cases in which ClinVar has rewritten the alleles since 2018 (reference at the site equal in both builds) or placed the variant elsewhere. The repeat check prevents one wrong case (chr2:31805878, GRCh38 has one more G there) and leaves 13 correct ones without a transfer.

HGVSg against ClinVar 2018 GRCh37 (`anno-wgs-validate clinvar`, all chromosomes): 385,254 written the same, 43,686 written differently, of which 43,680 give the same sequence when put into the reference. CSQ against gnomAD v2.1.1 (VEP 85, `anno-wgs-validate vcf … 85`): consequences and HGVSp equal in 99.99 % each on chr21 and chr22. The same sample on both builds (`anno-wgs-validate builds`, HG002 GIAB v4.2.1): 4,038,374 alleles with equal gnomAD, ClinVar and rsID values, none different.
