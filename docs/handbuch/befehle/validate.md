# anno-wgs-validate

Measures against independent truths and against VEP. The numbers in pull requests and the paper come from these commands; results are in `validation/results`.

| Command | Purpose |
|---|---|
| `vep <gtf> <fasta> <vep.txt.gz> <chrom> <105\|116> [differences.tsv]` | compare CSQ with a VEP output |
| `vcf <gtf> <fasta> <file.vcf.gz> <chrom> <105\|116\|85> [differences.tsv]` | compare CSQ with VEP fields in a VCF (e.g. gnomAD); `85` for gnomAD v2.1.1 on GRCh37 (rules 105, spellings of VEP 85 aligned) |
| `protein <gtf> <fasta> <chrom> <number> [seed] [116\|105] [errors.tsv]` | HGVSc, HGVSp and consequence of simulated variants against the sequence itself, without VEP: put the variant into the transcript, translate, compare ([how](../verfahren/csq.md)) |
| `hgvs <gtf> <fasta> <chrom> <number> [seed] [116\|105] [errors.tsv]` | every HGVSc, `n.` and HGVSg name in exon, intron and UTR, positions, codons, EXON/INTRON, splice and UTR consequences of simulated variants, read back on the genome, without VEP ([how](../verfahren/csq.md)) |
| `spiegel <gtf> <fasta> <chrom> <number> [seed] [116\|105] [cases.tsv]` | mirror test: chromosome, transcripts and variants turned to the opposite strand must give the same consequences and names |
| `sv <gtf> <fasta> <chrom> <number> [seed] [cases.tsv]` | consequences of simulated [structural variants](../verfahren/strukturvarianten.md) against the rebuilt chromosome: read the mRNA, translate it, compare; also on the opposite strand |
| `wechsel <old.vcf> <new.vcf> [cases.tsv]` | two outputs of `annotate` for the same input: how many variants lose or gain a consequence with IMPACT HIGH, by ClinVar classification |
| `clinvar ...` | HGVSg against ClinVar |
| `hgvsg-vep ...` | HGVSg of VEP against ClinVar |
| `namen ...` | HGVSc/HGVSp against ClinVar names on the MANE transcript |
| `clinvar-lesen <hgvs4variation.txt.gz> <MANE.summary.txt.gz> <mane.gtf> <fasta> <annotated.vcf> [cases.tsv]` | all ClinVar names on the MANE transcript: put the name of ClinVar and that of anno-wgs into the sequence and decide which one describes the variant |
| `haplotyp <samples.vcf.gz> <gtf> <fasta> <anno-wgs.vcf.gz> [vep.vcf] [cases.tsv]` | [HCSQ](../verfahren/hcsq.md) from SNVs against phased haplotypes; codons that also hold an indel or MNV are checked by `haplotyp-indel` |
| `haplotyp-indel <samples.vcf.gz> <gtf> <fasta> <anno-wgs.vcf.gz> [cases.tsv]` | [HCSQ](../verfahren/hcsq.md) with indels and MNVs: put the variants into the mRNA, translate the protein and compare it with the HGVSp |
| `bericht <PREFIX.variants.tsv> <sample.vcf.gz> <clinvar.vcf.gz> [diff.tsv]` | ClinVar findings of the [report](../formate/bericht.md) against a direct join of the input with the ClinVar VCF |
| `cds-filtern <in.vcf.gz\|in.bcf> <gtf> <out.vcf>` | shorten a multi-sample file to MANE CDS positions |
| `vergleich ...` | compare two annotated files |
| `builds <chain> <grch37.fasta> <anno37.vcf.gz> <anno38.vcf.gz> [diff.tsv]` | the same sample annotated on GRCh37 and GRCh38: compare gnomAD, ClinVar and rsID values per transferred allele |
| `liftover <chain> <grch37.fasta> <clinvar37.vcf.gz> <clinvar38.vcf.gz> [diff.tsv]` | transfer GRCh37→GRCh38 against ClinVar of the same VariationID ([GRCh37](../verfahren/grch37.md)) |

Each command prints its exact arguments when they are missing.
