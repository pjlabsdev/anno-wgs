# Strukturvarianten, ohne VEP als Maßstab

`anno-wgs-validate sv` setzt simulierte Deletionen, Verdopplungen, Inversionen, Einfügungen und
Bruchpunkte in das Chromosom ein, liest die mRNA daraus ab (vom Beginn des Transkripts, am Donor
hinaus, am nächsten Akzeptor wieder hinein), übersetzt sie und vergleicht mit der Ausgabe. GRCh38,
GENCODE 49, je Chromosom 600 Ereignisse, Saat 12, zusammen 15.000. Die Hälfte der Enden liegt absichtlich
an Exongrenzen, je ein Zehntel an Start oder Stoppcodon und an den Enden der Transkripte.

| Prüfung | falsch / geprüft |
|---|---|
| Gegenstrang: gleiche Folge, Namen, Nummern | 0 / 554.372 |
| ganzes Transkript betroffen | 0 / 18.002 |
| mRNA und Protein stehen noch, also nicht HIGH | 0 / 129.642 |
| mRNA zerstört, also HIGH | 0 / 237.960 |
| Protein geändert, eine Folge im CDS steht da | 0 / 14.599 |
| Leseraster ganzer verdoppelter Exons | 0 / 5.638 |
| nicht entscheidbar | 40.865 |

- **Nicht entscheidbar**: Das Protein bleibt gleich, die mRNA aber nicht; oder der Schnitt liegt genau auf
  der Grenze eines Introns; oder das CDS hat kein Stoppcodon am Ende.
- **Nicht geprüft**: 3.072 Paare auf chrY, deren Exons in der Referenz mit N maskiert sind.
- Die Regeln und diese Prüfung sind zusammen entstanden. Fehler, die beide teilen, etwa in der Annahme,
  welche von zwei Spleißstellen die Zelle nimmt, findet sie nicht.

## HG002

Strukturvarianten und Kopienzahlen von call-wgs (30x, 35.642 Zeilen): Vorher blieben in der SV-Datei 790
Allele ohne CSQ und alle 2.296 Kopienzahlen, jetzt 2. Die ganze Datei mit SNVs und Indels (4.048.342 Zeilen) bleibt
byte-gleich.

## ClinVar (Dezember 2026), 15.280 lange Indels

`anno-wgs-validate wechsel` vorher gegen nachher (`ANNO_EXON_WEG`, `ANNO_EXON_DOPPELT`):

| Einstufung | HIGH vorher | weg | neu |
|---|---|---|---|
| pathogen | 6.677 | 4 | 5 |
| ungeklärt | 1.650 | 5 | 1 |
| gutartig | 178 | 0 | 0 |
| ohne Einstufung | 393 | 0 | 0 |

Weg sind Verdopplungen ganzer Exons, die das Leseraster erhalten: jetzt `inframe_insertion` (MODERATE), vorher Spleißfehler.
Würde auch die Verdopplung einer einzelnen Exongrenze neu beurteilt, verlören 59 pathogene und 11 gutartige
Varianten HIGH. Deshalb bleibt es dort bei der Folge wie in VEP.

## Nachrechnen

```
for c in $(seq 1 22) X Y M; do
  anno-wgs-validate sv gencode.v49.transkripte.gtf.gz Homo_sapiens_assembly38.fasta chr$c 600 12
done
```
