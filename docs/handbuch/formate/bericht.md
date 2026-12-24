# Report part and result page

`anno-wgs annotate … --report`, or later `anno-wgs report out.vcf.gz`, writes next to the annotated VCF:

| File | Content |
|---|---|
| `PREFIX.report.json` | report part for the overall report of Genome, schema `genome.report.v1`, built as in apoe-wgs |
| `PREFIX.html` | result page in one file, without a network: German and English, tabs "Result" and "Details" (both without JavaScript), light and dark, prints on A4 with page numbers |
| `PREFIX.variants.tsv` | full list of findings with all values, column names in English |

The report reads only the finished VCF and the header of `PREFIX.log.jsonl`; it does not compute any annotation again. Whole HG002 (4.05 million lines): 12 s with 4 threads. Everything stays on the computer. Unlike the run log, the three files contain genotypes.

## What goes into the list

- `clinvar_plp`: ClinVar calls the allele pathogenic or likely pathogenic, also with low penetrance; "conflicting" does not count. The stars follow the review status in ClinVar (0 to 4).
- `rare_high`: rare and high impact by VEP on a relevant protein-coding transcript. Rare means below 1 % in gnomAD overall and in the groups afr, amr, eas, nfe and sas; not being in gnomAD counts as rare. If the sample has a joint consequence with other variants on every copy ([HCSQ](../verfahren/hcsq.md)), its impact counts: two frameshifts that cancel each other are not high impact, two missense variants that make a stop together are.
- `rare_moderate`: rare and moderate impact (e.g. missense, or high only when looked at alone). Only in the TSV.
- `rare_splice_shifted`: rare, without one of these effects, but an indel in a repeat that touches a splice site in an equivalent position ([FLAGS](../verfahren/csq.md) `splice_shifted`). The rows are only in the TSV, their number is in the key findings.

Only alleles that the sample carries are counted (`--sample`, default: the first). Without a sample all alleles count, without a genotype.

## Transcript

Relevant is MANE Select, MANE Plus Clinical or the canonical transcript; if a gene has none of these (GENCODE v19 on GRCh37), any protein-coding one. If a variant hits several genes, the order is: coding, UTR or splice site before an exon of a named RNA gene, before intron, before neighbourhood (the nearest gene); unnamed lncRNA last.

## ACMG SF genes

List ACMG SF v3.3 (84 genes, doi:10.1016/j.gim.2025.101454). `acmg_sf` in the TSV:

| Value | Meaning |
|---|---|
| `yes` | rule met: one copy; for recessive genes homozygous or hemizygous |
| `two_variants_phase_unknown` | two different variants in the same recessive gene, phase open |
| `carrier` | one copy in a recessive gene |
| `.` | not on the list or not covered |

Special rules: HFE only p.Cys282Tyr homozygous; TTN only truncating; APOB and PCSK9 only not truncating (the list has familial hypercholesterolaemia); ABCD1 hemizygous, homozygous or two variants. The report does not check whether the disease in ClinVar matches the list.

## Well supported

`well_supported = yes`: FILTER is PASS or empty, depth from 10, GQ from 20 and share of the variant in the reads from 20 %. If DP or GQ is missing in the VCF, the genotype does not count as supported. Weakly supported findings stay in the list and carry a `?`.

## Unsure according to the caller

call-wgs marks calls with `INFO/UNSURE` whose variant or genotype is not certain, and gives the reason in `INFO/DOUBT`. The report shows such findings with “(unsure)” in every table, sorts them behind the certain ones and counts them in the key findings. A single ACMG SF finding also gets the reason, and its certainty is `none`. `variants.tsv` then has two more columns at the end: `caller_unsure` (`yes`, `no`) and `caller_doubt` (reasons as in the VCF, `.` if only the probability is too low). For a VCF whose header does not declare `UNSURE`, `variants.tsv` is unchanged. `ANNO_UNSICHER=0` ignores the flag.

## Checked

`anno-wgs-validate bericht` joins the input VCF with the ClinVar VCF itself. All 306,115 pathogenic or likely pathogenic entries from ClinVar 2025-05-04 as an artificial sample: 306,115 found, 0 too many, all stars equal, gene as in ClinVar in 305,998 of 306,080 cases. HG002: 4 of 4.
