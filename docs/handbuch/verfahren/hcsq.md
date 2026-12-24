# Haplotype consequences (HCSQ)

If several variants of a sample lie in the same codon on the same haplotype (homozygous or phased together), they change the protein jointly. The single statements in `CSQ` are then almost always wrong. For this anno-wgs also writes `INFO/HCSQ`; `CSQ` stays as in VEP.

## Fields

`Feature|Sample|Haplotype|Positions|Codons|Amino_acids|Consequence|HGVSp`, several statements separated by commas. `Sample` counts the sample columns from 1, `Haplotype` is 1 or 2, `Positions` are the `POS` of all lines involved. The same statement is on each of these lines.

## Method

- Only SNVs: the bases are replaced in the codon and the codon is translated.
- With an indel or MNV: all variants connected through shared codons are joined into one allele and rated by the VEP rules like a single variant. Example: a deletion of one base and an insertion of one base in the same codon are two frameshifts on their own, but together an exchange of one amino acid.
- If the variants cancel each other out, the statement is `no_sequence_alteration`.

## No statement

- heterozygous without phase or in different phase sets (`PS`)
- variants that overlap each other
- indel or MNV at the border of an exon or with a partner beyond the intron
- an insertion exactly between two codons touches neither of them

Two frameshifts in different codons that cancel each other out are not joined.

## Switches and measurement

`ANNO_HCSQ_INDEL=0` writes HCSQ from SNVs only, `ANNO_HAPLOTYP=0` none at all. Measured with [`anno-wgs-validate haplotyp` and `haplotyp-indel`](../befehle/validate.md) on phased haplotypes from HGDP+1KG and GIAB HG002.
