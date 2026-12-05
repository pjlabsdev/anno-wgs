# Mehrere SNVs im selben Codon auf einem Haplotyp (HGDP + 1000 Genomes)

- Proben: gnomAD HGDP+1KG, phasiert mit SHAPEIT5, GRCh38
  (`gs://gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chrN.filtered.SNV_INDEL.phased.shapeit5.bcf`),
  rund 4.100 Menschen. chr21 Entwicklungssatz, chr22 Prüfsatz.
- Vorher mit `anno-wgs-validate cds-filtern` auf MANE-CDS-Positionen gekürzt
  (chr21: 7.301 von 1.054.083 Datensätzen, chr22: 15.719 von 1.093.149).
- Wahrheit wie in `../haplotyp_hg002`: Referenz, MANE-Select-CDS (GENCODE 39)
  und genetischer Code, eigener Prüfcode.
- Fall: eine Probe, ein Haplotyp, ein Codon mit mindestens zwei SNVs. Die
  Haplotypen kommen aus statistischer Phasierung; bei homozygoten Paaren hängt
  nichts an der Phase.
- VEP 116.3 im GTF-Modus auf den 181 betroffenen Varianten.

| | Fälle | Kombinationen | anno-wgs HCSQ richtig | VEP 116.3 richtig |
|---|---|---|---|---|
| chr21 | 15.998 (3.989 Proben) | 33 | 15.998 | 0 |
| chr22 | 5.128 (3.102 Proben) | 56 | 5.128 | 1 |

Der eine Fall, in dem VEP stimmt: beide Einzeländerungen sind synonym und das
gemeinsame Codon auch (ENST00000526893, Leu27). Ausgelassen (in Wahrheit und
anno-wgs): 3 Fälle auf chr22 mit zwei verschiedenen ALT an derselben Position
auf einem Haplotyp, ein Widerspruch der aufgeteilten Panel-Datensätze. Eine Kombination (Transkript, Positionen, Änderung)
betrifft oft viele Menschen; am häufigsten ENST00000360770 chr21:44666840 G>A
mit 44666841 C>T (6.322 Haplotypen, tatsächlich Ala->Met, VEP meldet zwei
Einzeländerungen). Liste je Kombination: `kombinationen_chrN.tsv`.

Prüffehler, behoben: Aufgeteilte mehrallelische Stellen haben mehrere Zeilen
je Position; der Prüfcode las nur eine davon und zählte auf chr22 zunächst
5 richtige Fälle als fehlend. Schlüssel ist jetzt Position und ALT.

Befehle:

```sh
anno-wgs-validate cds-filtern hgdp1kgp_chr22.filtered.SNV_INDEL.phased.shapeit5.bcf gencode.v39.annotation.gtf.gz cds22.vcf.gz
anno-wgs annotate --gtf gencode.v39.annotation.gtf.gz --fasta Homo_sapiens_assembly38.fasta -i cds22.vcf.gz -o anno22.vcf.gz
anno-wgs-validate haplotyp cds22.vcf.gz gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta anno22.vcf.gz hgdp.vep116.vcf faelle22.tsv
```
