# Namen, Positionen und Folgen im ganzen Gen, ohne VEP als Maßstab

`protein_unabhaengig` prüft nur, was am Protein geschieht. Hier geht es um das ganze Gen mit Introns,
UTR und nicht kodierenden Transkripten, wieder ohne VEP. GRCh38, GENCODE 49, je Chromosom 40.000
simulierte Varianten in und um alle Transkripte (chrM 20.000), zusammen 910.213. Eine von 200 ist eine
Deletion oder Verdopplung von 900 bis 5.900 Basen, also oft über ganze Exons und Introns.

## Zurückgelesen am Genom

`anno-wgs-validate hgvs` liest jeden Namen (HGVSc, `n.` und HGVSg) am Genom zurück: Er muss dieselbe
Sequenz ergeben wie die Variante, am weitesten 3' liegen und die Form haben, die HGVS verlangt
(Verdopplung als `dup` und so weiter). Positionen, Codons, EXON, INTRON, Spleiß- und UTR-Folgen werden
aus Exons, CDS und Codontabelle neu bestimmt. Bei einem Indel in einer Wiederholung genügt es, wenn
alle Angaben zu einer der gleichwertigen Lagen passen.

| Falsch / geprüft | wie VEP | jetzt |
|---|---|---|
| Name im Exon | 38.002 / 10.614.103 | 0 / 10.614.103 |
| Name im Exon, Form | 10.860 / 10.576.101 | 0 / 10.614.103 |
| Name im Intron | 84.652 / 14.363.722 | 0 / 14.363.722 |
| Name im Intron, Form | 22.616 / 14.279.070 | 0 / 14.363.722 |
| HGVSg | 0 / 910.213 | 0 / 910.213 |
| Spleißfolge | 28.482 / 16.390.120 | 0 / 16.390.333 |
| Spleißfolge einer Einfügung | 14 / 8.586.615 | 0 / 8.586.615 |
| Folge in UTR und Intron | 2.999 / 16.390.120 | 0 / 16.390.333 |
| UTR-Folge einer Einfügung | 0 / 4.362.800 | 0 / 4.335.232 |
| Folge neben dem Gen | 0 / 9.726 | 0 / 9.513 |
| EXON | 0 / 20.088.872 | 0 / 20.019.857 |
| INTRON | 0 / 21.234.791 | 0 / 21.255.190 |
| cDNA_position | 0 / 10.979.887 | 0 / 10.906.863 |
| CDS_position | 0 / 4.497.103 | 0 / 4.459.572 |
| Protein_position | 0 / 2.994.308 | 0 / 2.992.155 |
| Codons einer SNV | 0 / 926.727 | 0 / 926.727 |
| Folge einer SNV am Protein | 11 / 926.628 | 0 / 926.628 |

- „wie VEP“: dieselbe Version mit `ANNO_MT=0 ANNO_HGVSP_PROTEIN=0 ANNO_FOLGE=0 ANNO_HGVSC_ENDE=0
  ANNO_HGVSC_STOPP=0 ANNO_HGVSC_PHASE=0 ANNO_SPLEISS=0 ANNO_ALLEL_LINKS=0 ANNO_SPLEISS_LAGE=0
  ANNO_STOPP_GLEICH=0 ANNO_FOLGE_RAND=0 ANNO_HGVS_WEIT=0`, geschrieben von anno-wgs.
- **Namen**: Fast alle Fehler liegen in Transkripten, deren CDS mitten im Codon beginnt. VEP zählt die
  fehlenden Basen bei einer SNV mit, bei Indels und Introns nicht.
- **Spleißfolgen**: Bei ungleich langen Allelen nimmt VEP die Länge des längeren, bei einer MNV behält
  es `splice_region_variant` nur vom letzten Teil.

## Spiegelprobe

`anno-wgs-validate spiegel` dreht Chromosom, Transkripte und Varianten auf den Gegenstrang. Dort liegt
ein Indel der VCF am anderen Ende einer Wiederholung; das Ergebnis darf daran nicht hängen. Zu den simulierten Varianten kommen alle rund um
Start- und Stoppcodon jedes kodierenden Transkripts (wie in `protein_unabhaengig`).

| Verschieden / geprüft | wie VEP | jetzt |
|---|---|---|
| Consequence | 3.087.495 / 52.642.105 | 0 / 52.642.105 |
| HGVSc | 1.182.652 / 52.642.105 | 0 / 52.642.105 |
| HGVSp | 433.871 / 52.642.105 | 0 / 52.642.105 |

## Schwere Folgen an ClinVar gemessen

`anno-wgs-validate wechsel` vergleicht zwei Ausgaben zu derselben Eingabe und zählt, wie viele Varianten
eine Folge mit IMPACT HIGH verlieren oder bekommen. Eingabe: alle Indels aus ClinVar, Transkripte: MANE.
Die Regel an Spleißstellen wurde an ClinVar 2025-05 gewählt. In einer ersten Fassung verloren dort 60
pathogene Indels ihre schwere Folge. Einzeln angesehen, war bei vielen die Spleißstelle zwar noch da,
aber geschwächt: Pyrimidintrakt verkürzt, ein zweites `AG` davor, die Base vor dem `AG` zur Purinbase
geworden, das ganze Exon weg, oder Exon samt Donor verdoppelt. Diese Fälle gelten jetzt als verändert.
Die Einträge, die bis zum 21.12.2026 dazukamen, bestimmten die Regel nicht, waren bei dieser
Verschärfung aber schon bekannt (erste Fassung dort: 19 verloren, 76 neu). Sie sind keine ungesehene Messung.

| ClinVar | Einstufung | HIGH vorher | nicht mehr HIGH | neu HIGH |
|---|---|---|---|---|
| 2025-05, 251.650 Indels | pathogen | 124.071 | 29 | 311 |
| | gutartig | 1.246 | 233 | 52 |
| neu bis 2026-12, 64.062 Indels | pathogen | 32.463 | 14 | 84 |
| | gutartig | 262 | 22 | 8 |

Die 43 pathogenen Indels, die keine schwere Folge mehr haben, sind einzeln angesehen. Es sind vor allem
Deletionen ganzer Codons im Exon (HPRT1, RYR1, SPG7, PDHA1), die über das Protein pathogen sind und die
Folge `inframe_deletion` behalten, und kurze Deletionen im Intron, nach denen Akzeptor und Trakt wieder
dastehen. Damit keiner davon untergeht, steht in FLAGS `splice_shifted`, wenn eine gleichwertige Lage
die Spleißstelle trifft. Im Bericht erscheinen alle 43: 29 über ihren ClinVar-Eintrag im Paket, 4 als
`rare_moderate`, 10 als `rare_splice_shifted`. In HG002 tragen 164 Varianten den Hinweis, keine davon
ist selten und in einem maßgeblichen kodierenden Transkript.

HG002 (GIAB, ganzes Genom, alle Transkripte): 52 von 1.494 Varianten verlieren eine schwere Folge, 52
bekommen eine, etwa rs72613567 in HSD17B13 (T>TA, `splice_donor_variant`, vorher nur `splice_region_variant`).
Die Einfügung ist als Spleißvariante mit Funktionsverlust beschrieben (Abul-Husn 2018, N Engl J Med 378:1096).

```sh
anno-wgs-validate hgvs gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chr1 40000 11 116
anno-wgs-validate spiegel gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chr1 40000 11 116
anno-wgs-validate wechsel clinvar.alt.vcf clinvar.neu.vcf
```
