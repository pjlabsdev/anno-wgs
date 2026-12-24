# Indels und MNVs im selben Codon auf einem Haplotyp

- Wahrheit: `anno-wgs-validate haplotyp-indel` setzt alle Varianten der Gruppe in die mRNA
  des MANE-Transkripts ein (GENCODE 49, eigene GTF-Auswertung) und übersetzt bis zum ersten
  Stopp. Richtig ist eine Angabe nur, wenn ihre HGVSp genau dieses Protein ergibt und an
  jeder Zeile der Gruppe steht.
- Fall: eine Probe, ein Haplotyp, mindestens zwei Varianten mit gemeinsamem Codon, davon
  mindestens ein Indel oder MNV. Ohne überlappende Allele, alle Teile in einem Exon.
- Einzelangaben: die HGVSp in `CSQ` nach den Regeln von VEP 116, geschrieben von anno-wgs.
  Ensembl VEP selbst lief auf diesen Fällen nicht.
- Echte Daten: HGDP+1KG (HGDP und 1000 Genomes) wie in `../haplotyp_hgdp1kg`, auf MANE-CDS gekürzt. chr21 und chr22
  dienten der Entwicklung. chr19 wurde erst nach dem letzten Eingriff in das Verfahren
  geladen und einmal gemessen.
- Simulation: `validation/skripte/haplotyp_indel_sim.py`, weil die echten Daten keine MNVs
  enthalten. Nach Seed 3 wurde eine Schreibweise geändert (mehrere gleich gebliebene
  Aminosäuren, 2 Fälle), danach alle drei neu gemessen.

| Daten | Fälle | verschiedene Gruppen | HCSQ richtig | Einzelangaben richtig |
|---|---|---|---|---|
| HGDP+1KG chr21 | 10 | 4 | 10 | 0 |
| HGDP+1KG chr22 | 43 | 6 | 43 | 0 |
| HGDP+1KG chr19 (ungesehen) | 138 | 32 | 138 | 0 |
| Simulation Seed 1, chr22 | 3.829 | 2.846 | 3.829 | 7 |
| Simulation Seed 2, chr21 | 1.796 | 1.335 | 1.796 | 2 |
| Simulation Seed 3, chr22 | 3.828 | 2.874 | 3.828 | 8 |

Nur SNVs (`haplotyp`), mit demselben Programm: chr21 15.998 von 15.998, chr22 5.128 von
5.128, chr19 (ungesehen) 43.375 von 43.375. HG002 hat auf MANE keinen Fall mit Indel oder MNV.

Mit `ANNO_HCSQ_INDEL=0` ist die Ausgabe byte-gleich zum Stand davor (HG002 ganz, md5
d14a517f; HGDP+1KG chr21). Kosten auf HG002 ganz: 3,3 s Rechenzeit über alle Threads,
Laufzeit 60,4 s ohne und 62,9 s mit (je ein Lauf, 4 Threads).

## Leserasterverschiebungen, die einander aufheben

Eine Gruppe reicht hier auch von einer Rasterverschiebung bis zu der, die das Leseraster auf
demselben Haplotyp wieder herstellt (nächste Verschiebung höchstens 100 Basen entfernt, selbes
Exon), mit allen Varianten dazwischen. Prüfprogramm und Annotation bilden die Gruppen
getrennt. chr16 wurde nach dem letzten Eingriff in das Verfahren einmal gemessen.

| Daten | Fälle | davon nur über das Raster verbunden | verschiedene Gruppen | HCSQ richtig | Einzelangaben richtig |
|---|---|---|---|---|---|
| HGDP+1KG chr21 | 255 | 245 | 9 | 255 | 0 |
| HGDP+1KG chr22 | 112 | 69 | 16 | 112 | 0 |
| HGDP+1KG chr16 (ungesehen) | 8.172 | 8.045 | 19 | 8.172 | 0 |
| GIAB HG002, ganzes Genom | 4 | 4 | 2 | 4 | 0 |
| Rastersimulation Seed 1, chr22 | 5.893 | 5.849 | 4.395 | 5.893 | 0 |
| Rastersimulation Seed 2, chr19 | 17.831 | 17.731 | 13.314 | 17.831 | 1 |
| Rastersimulation Seed 3, chr17 | 16.732 | 16.620 | 12.636 | 16.732 | 0 |
| Simulation Seed 1, chr22 | 4.676 | 1.451 | 3.742 | 4.676 | 5 |
| Simulation Seed 2, chr21 | 2.195 | 660 | 1.747 | 2.195 | 2 |
| Simulation Seed 3, chr22 | 4.677 | 1.389 | 3.730 | 4.677 | 7 |

8.011 der Fälle auf chr16 sind dieselbe Gruppe in ZFPM1 (zwei Löschungen, p.Glu444_Pro445delinsAla).
SNVs allein auf chr16 (`haplotyp`): 9.497 von 9.497. Die Simulationen deckten zwei Fehler
auf (Leserichtung auf dem Minusstrang, Abstand genau an der Grenze); danach neu gemessen.
Simulation: `validation/skripte/haplotyp_raster_sim.py`. Mit `ANNO_HCSQ_RASTER=0` ist HG002
byte-gleich zum Stand davor (md5 996c274b), 54,8 s; Vorgabe 58,3 s (je ein Lauf, HCSQ
12,7 und 11,8 s Rechenzeit).

## Nachrechnen

Listen je Gruppe mit Leseraster: `chr16.tsv`, `chr21_raster.tsv`, `chr22_raster.tsv`, `hg002_raster.tsv`; nur Codons: übrige `chrN.tsv` (Transkript, Varianten, HGVSp aus HCSQ, Zahl der Haplotypen).

```sh
anno-wgs-validate cds-filtern hgdp1kgp_chr19.filtered.SNV_INDEL.phased.shapeit5.bcf gencode.v49.annotation.gtf.gz cds19.vcf.gz
anno-wgs annotate --gtf gencode.v49.annotation.gtf.gz --fasta Homo_sapiens_assembly38.fasta -i cds19.vcf.gz -o anno19.vcf.gz
anno-wgs-validate haplotyp-indel cds19.vcf.gz gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta anno19.vcf.gz chr19.tsv
```
