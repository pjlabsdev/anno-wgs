# HGVSc, HGVSp und Folge ohne VEP als Maßstab

Der Vergleich mit VEP findet nur Fehler, die VEP nicht auch macht. Hier ist die Wahrheit die
Sequenz selbst: `anno-wgs-validate protein` setzt jede Variante am Genom in das gespleißte
Transkript ein, übersetzt neu und wendet HGVSc und HGVSp auf das Referenztranskript und das
Referenzprotein an. Ergibt sich nicht genau dieselbe Sequenz, ist die Angabe falsch. Eine Deletion, Verdopplung
oder Einfügung darf sich außerdem im Exon nicht weiter nach 3' schieben lassen. Die Folge
wird an Start und Stopp gegen das echte Protein geprüft (`src/pruefung.rs`, eigene Codontabelle,
eigenes Lesen der Namen).

- Varianten: simuliert in und an den CDS-Exons (20 % SNV, 35 % Deletionen, 15 % zufällige
  Einfügungen, 20 % Verdopplungen, 10 % MNV und Delins), GRCh38, GENCODE 49.
- Entwicklung chr21 und chrM, Prüfsatz chr22.
- „wie VEP“: dieselbe Version mit `ANNO_MT=0 ANNO_HGVSP_PROTEIN=0 ANNO_FOLGE=0 ANNO_HGVSC_ENDE=0`,
  also die Regeln von VEP 116.

| Falsch / geprüft | chr21 wie VEP | chr21 | chr22 wie VEP | chr22 | chrM wie VEP | chrM |
|---|---|---|---|---|---|---|
| HGVSp | 1.379 / 550.714 | 0 / 551.012 | 1.096 / 717.634 | 0 / 718.127 | 2.777 / 10.167 | 0 / 10.197 |
| HGVSp am Start | 362 / 696 | 0 / 1.153 | 493 / 710 | 0 / 1.320 |  |  |
| HGVSp, CDS ohne einfachen Stopp | 39 / 16.462 | 0 / 16.452 | 223 / 22.860 | 167 / 22.808 | 2.822 / 9.774 | 0 / 9.778 |
| HGVSc | 48 / 594.948 | 0 / 594.948 | 62 / 779.408 | 0 / 779.408 | 22 / 20.023 | 0 / 20.023 |
| HGVSc, 3'-Regel | 0 / 455.482 | 0 / 455.530 | 0 / 599.000 | 0 / 599.062 | 0 / 15.381 | 0 / 15.403 |
| HGVSc nahe einem Transkriptende | 31.954 / 342.535 | 0 / 342.651 | 78.897 / 898.563 | 0 / 899.061 | 319 / 2.132 | 0 / 2.132 |
| HGVSc über ein Transkriptende | 89.383 / 130.973 | 0 / 131.656 | 235.716 / 343.844 | 0 / 345.472 | 545 / 813 | 0 / 819 |
| Folge und HGVSp nahe einem Transkriptende | 2.887 / 29.530 | 0 / 29.813 | 9.247 / 94.505 | 0 / 94.973 | 801 / 4.455 | 0 / 4.717 |
| Folge am Start | 211 / 571.874 | 0 / 571.874 | 178 / 746.056 | 0 / 746.056 | 36 / 19.998 | 0 / 19.992 |
| Folge am Protein | 29 / 554.030 | 0 / 554.030 | 25 / 720.940 | 0 / 720.940 | 0 / 10.197 | 0 / 10.197 |

Zusammen in Transkripten mit genau einem Stopp am Ende des CDS: 0 von 1.279.336 HGVSp falsch, nach den
Regeln von VEP 5.252.

Von den 2.475 falschen HGVSp auf chr21 und chr22 sind 782 Stoppverluste (`extTer`), meist nur wegen
der Zählweise: Nach HGVS ist die Zahl die Lage des neuen Stopps in der angehängten Folge, VEP nennt eins weniger.

Die drei Zeilen zum Transkriptende sind keine Zufallsvarianten: Rund um beide Enden jedes
kodierenden Transkripts werden Deletionen und Verdopplungen von 1 bis 13 Basen, eine Einfügung
und eine Umkehrung geprüft. Nahe am Ende fehlt der Name nach VEP-Regeln, wenn die Verschiebung
über das Ende geht. Reicht die Variante selbst darüber hinaus, schneidet VEP 116 sie ab und nennt
eine kleinere Änderung. anno-wgs nennt sie nur, wenn es eine gleichwertige Lage ganz im
Transkript gibt, sonst bleibt HGVSc leer.

Die 132 HGVSc wie VEP in der ersten Zeile liegen am Transkriptende: 131 fehlen, weil die 3'-Verschiebung über das Ende
hinausgeht, 1 nennt eine Base außerhalb des Transkripts.

Die 167 offenen auf chr22 liegen alle in GSTT2, CYP2D7 und FAM246C (`chr22_fehler.tsv`). Dort
steht auf GRCh38 ein Stopp mitten im CDS; das Protein der Datenbank ist länger als das, was sich
aus dem Genom ergibt. Welches Protein gemeint ist, lässt sich aus der Sequenz nicht entscheiden.
Die Namen folgen wie in VEP dem CDS der Datenbank.

```sh
anno-wgs-validate protein gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chr21 60000 1 116
anno-wgs-validate protein gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chrM 20000 1 116
```
