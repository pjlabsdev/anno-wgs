# Ungesehene Messung chr13 und chr17

- Eingefrorene Version: Commit f68331f, einmal gemessen, danach nichts nachgestellt.
- Wahrheit: gnomAD 4.1 Exome, CSQ von VEP 105 (Cache), Transkripte GENCODE 39.
- Befehl: `anno-wgs-validate vep gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta exN.vep.tsv.gz chrN 105`

| Chromosom | Varianten | Paare | Abweichungen | Ursache |
|---|---|---|---|---|
| chr13 | 3.549.140 | 24.200.188 | 657 Consequence | alle reife miRNA |
| chr17 | 10.744.750 | 115.179.000 | 3.877 Consequence | alle reife miRNA |

Alle übrigen Felder (EXON, INTRON, Positionen, Amino_acids, Codons, DISTANCE,
HGVSc, HGVSp) sind auf beiden Chromosomen zu 100 % gleich. Die reifen miRNA
stehen im VEP-Cache (aus miRBase), nicht im GENCODE-GTF.

chr13 und chr17 sind damit verbraucht und gelten ab jetzt als Prüfdaten.

Nachtrag 24.12.2026: Mit der eingebauten Tabelle der reifen miRNA sind es 0 und 52
([mirna_2026_12](../mirna_2026_12/README.md)).
