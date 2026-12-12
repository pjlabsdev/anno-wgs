# Mehrere SNVs im selben Codon auf einem Haplotyp (HG002)

- Proben: GIAB HG002 NISTv4.2.1, GRCh38, Benchmark-VCF chr1-22
  (`giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`).
- Wahrheit: aus Referenz (GRCh38), MANE-Select-CDS aus GENCODE 39 und dem
  genetischen Code, berechnet im Prüfprogramm mit eigener GTF-Auswertung und
  eigener Codontabelle, ohne VEP und ohne den Code von anno-wgs.
- Fall: Codon eines MANE-Transkripts mit mindestens zwei SNVs auf demselben
  Haplotyp (homozygot, oder phasiert mit gleichem Phasenblock). In HG002 sind
  es 26 Codons, alle homozygot, also 52 Fälle (je Haplotyp einer).
- VEP 116.3 im GTF-Modus auf genau diesen Varianten
  (`skripte/vep116_hgvsg.sh` mit GTF der betroffenen Transkripte).

| | richtig | falsch |
|---|---|---|
| anno-wgs HCSQ | 52 | 0 |
| anno-wgs CSQ (je Variante, wie VEP) | 0 | 52 |
| VEP 116.3 | 0 | 52 |

VEP nennt für jede der beiden Varianten eine eigene Aminosäureänderung; die
tatsächliche Änderung des Proteins ist die des gemeinsamen Codons (Beispiel
chr1:19694500 A>G und 19694501 C>T, ENST00000294543: VEP zweimal eine
Einzeländerung, tatsächlich p.Arg478His). CSQ bleibt wie VEP, damit die
VEP-Vergleiche gültig bleiben; HCSQ kommt dazu.

`ANNO_HAPLOTYP=0`: ohne HCSQ, Ausgabe gleich der von anno-wgs ohne HCSQ
(HG002 geprüft, Datei ohne die HCSQ-Angaben byte-gleich).

Befehle:

```sh
anno-wgs annotate --gtf gencode.v39.annotation.gtf.gz --fasta Homo_sapiens_assembly38.fasta -i HG002.vcf.gz -o HG002.anno.vcf.gz
anno-wgs-validate haplotyp HG002.vcf.gz gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta HG002.anno.vcf.gz hap.vep116.vcf faelle.tsv
```
