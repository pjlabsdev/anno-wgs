# Namen, Positionen und Folgen im ganzen Gen, ohne VEP als Maßstab

`protein_unabhaengig` prüft nur, was am Protein geschieht. Hier geht es um das ganze Gen mit Introns,
UTR und nicht kodierenden Transkripten, wieder ohne VEP. GRCh38, GENCODE 49, je Chromosom 40.000
simulierte Varianten in und um alle Transkripte (chrM 20.000), zusammen 905.403.

## Zurückgelesen am Genom

`anno-wgs-validate hgvs` liest jeden Namen (HGVSc, `n.` und HGVSg) am Genom zurück: Er muss dieselbe
Sequenz ergeben wie die Variante, am weitesten 3' liegen und die Form haben, die HGVS verlangt
(Verdopplung als `dup` und so weiter). Positionen, Codons, EXON, INTRON, Spleiß- und UTR-Folgen werden
aus Exons, CDS und Codontabelle neu bestimmt. Bei einem Indel in einer Wiederholung genügt es, wenn
alle Angaben zu einer der gleichwertigen Lagen passen.

| Falsch / geprüft | wie VEP | jetzt |
|---|---|---|
| Name im Exon | 32.445 / 10.603.252 | 0 / 10.603.252 |
| Name im Exon, Form | 7.906 / 10.570.807 | 0 / 10.603.252 |
| Name im Intron | 80.722 / 14.273.863 | 0 / 14.273.863 |
| Name im Intron, Form | 31 / 14.193.141 | 0 / 14.273.863 |
| HGVSg | 0 / 905.403 | 0 / 905.403 |
| Spleißfolge | 28.482 / 16.346.812 | 0 / 16.347.025 |
| Spleißfolge einer Einfügung | 14 / 8.529.223 | 0 / 8.529.223 |
| Folge in UTR und Intron | 2.950 / 16.346.812 | 0 / 16.347.025 |
| UTR-Folge einer Einfügung | 0 / 4.329.645 | 0 / 4.306.872 |
| Folge neben dem Gen | 0 / 9.721 | 0 / 9.508 |
| EXON | 0 / 20.035.659 | 0 / 19.969.487 |
| INTRON | 0 / 21.144.020 | 0 / 21.169.538 |
| cDNA_position | 0 / 10.962.700 | 0 / 10.892.539 |
| CDS_position | 0 / 4.489.904 | 0 / 4.454.057 |
| Protein_position | 0 / 2.990.923 | 0 / 2.988.785 |
| Codons einer SNV | 0 / 926.727 | 0 / 926.727 |
| Folge einer SNV am Protein | 0 / 926.628 | 0 / 926.628 |

- „wie VEP“: dieselbe Version mit `ANNO_HGVSC_PHASE=0 ANNO_SPLEISS=0 ANNO_ALLEL_LINKS=0
  ANNO_SPLEISS_LAGE=0 ANNO_STOPP_GLEICH=0`, geschrieben von anno-wgs.
- **Namen**: Fast alle Fehler liegen in Transkripten, deren CDS mitten im Codon beginnt. VEP zählt die
  fehlenden Basen bei einer SNV mit, bei Indels und Introns nicht.
- **Spleißfolgen**: Bei ungleich langen Allelen nimmt VEP die Länge des längeren, bei einer MNV behält
  es `splice_region_variant` nur vom letzten Teil.

## Spiegelprobe

`anno-wgs-validate spiegel` dreht Chromosom, Transkripte und Varianten auf den Gegenstrang. Dort liegt
ein Indel der VCF am anderen Ende einer Wiederholung; das Ergebnis darf daran nicht hängen.

| Verschieden / geprüft | wie VEP | jetzt |
|---|---|---|
| Consequence | 967.642 / 24.933.030 | 1 / 24.933.030 |
| HGVSc | 19.255 / 24.933.030 | 0 / 24.933.030 |
| HGVSp | 57.350 / 24.933.030 | 0 / 24.933.030 |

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
