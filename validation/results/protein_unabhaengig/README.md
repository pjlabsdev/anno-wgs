# HGVSc, HGVSp und Folge ohne VEP als Maßstab

Der Vergleich mit VEP findet nur Fehler, die VEP nicht auch macht. Hier ist die Wahrheit die
Sequenz selbst: `anno-wgs-validate protein` setzt jede Variante am Genom in das gespleißte
Transkript ein, übersetzt neu und wendet HGVSc und HGVSp auf das Referenztranskript und das
Referenzprotein an. Ergibt sich nicht genau dieselbe Sequenz, ist die Angabe falsch. Eine Deletion, Verdopplung
oder Einfügung darf sich außerdem im Exon nicht weiter nach 3' schieben lassen. Die Folge
wird an Start und Stopp gegen das echte Protein geprüft (`src/pruefung.rs`, eigene Codontabelle,
eigenes Lesen der Namen).

- Varianten: simuliert in und an den CDS-Exons (20 % SNV, 35 % Deletionen, 15 % zufällige
  Einfügungen, 20 % Verdopplungen, 10 % MNV und Delins), 40.000 je Chromosom, GRCh38, GENCODE 49.
- Dazu rund um beide Enden jedes kodierenden Transkripts Deletionen und Verdopplungen von 1 bis 13
  Basen, eine Einfügung und eine Umkehrung.
- „wie VEP“: dieselbe Version mit `ANNO_MT=0 ANNO_HGVSP_PROTEIN=0 ANNO_FOLGE=0 ANNO_HGVSC_ENDE=0
  ANNO_HGVSC_STOPP=0`, also die Regeln von VEP 116, geschrieben von anno-wgs.
- Alle Chromosomen dienten der Entwicklung: Jede gefundene Abweichung wurde angesehen und entweder im
  Programm oder, wenn die Regel zu streng war, im Prüfer behoben.

| Falsch / geprüft | chr1 bis 22, X, Y wie VEP | chr1 bis 22, X, Y | chrM wie VEP | chrM |
|---|---|---|---|---|
| HGVSp | 19.269 / 9.238.629 | 0 / 9.247.565 | 2.777 / 10.167 | 0 / 10.197 |
| HGVSp am Start | 7.012 / 11.811 | 0 / 19.215 |  |  |
| HGVSc | 771 / 10.172.324 | 0 / 10.172.315 | 22 / 20.023 | 0 / 20.023 |
| HGVSc, 3'-Regel | 0 / 7.834.237 | 0 / 7.834.994 | 0 / 15.381 | 0 / 15.403 |
| HGVSc nahe einem Transkriptende | 3.292.375 / 36.136.845 | 0 / 36.151.020 | 319 / 2.132 | 0 / 2.132 |
| HGVSc über ein Transkriptende | 9.444.511 / 13.825.986 | 0 / 13.892.286 | 545 / 813 | 0 / 819 |
| Folge am Start | 2.755 / 9.647.287 | 0 / 9.610.766 | 36 / 19.998 | 0 / 19.992 |
| Folge am Protein | 543 / 9.286.487 | 0 / 9.250.920 | 3 / 10.197 | 0 / 10.197 |
| Folge und HGVSp nahe einem Transkriptende | 191.148 / 2.795.910 | 0 / 2.891.521 | 596 / 3.807 | 0 / 4.057 |
| HGVSp, CDS ohne einfachen Stopp | 187.470 / 1.361.870 | 2.709 / 1.273.930 | 3.039 / 10.422 | 0 / 10.438 |

Je Chromosom: `je_chromosom.tsv`.

- **HGVSp**: Transkripte mit genau einem Stopp am Ende des CDS. Zusammen mit chrM keiner von
  9.257.762 Namen falsch, nach den Regeln von VEP 22.046. Ein Teil davon ist nur die Zählweise von `extTer`: Nach HGVS ist
  die Zahl die Lage des neuen Stopps in der angehängten Folge, VEP nennt eins weniger.
- **Nahe an einem Transkriptende** fehlt der Name nach VEP-Regeln, wenn die Verschiebung über das Ende
  geht. **Über ein Ende**: VEP 116 schneidet die Variante ab und nennt eine kleinere Änderung. anno-wgs
  nennt sie nur, wenn es eine gleichwertige Lage ganz im Transkript gibt, sonst bleibt HGVSc leer.
- **Nicht geprüft** werden hier Namen von Intronbasen (`+`, `-`), das geschieht in
  [lage_unabhaengig](../lage_unabhaengig/README.md).
- **Offen**: 2.709 Proteinnamen in 53 Genen (`offene_gene.tsv`). Dort steht auf GRCh38 ein Stopp mitten im
  CDS, etwa in Riechrezeptoren, KIR2DS4 und CYP2D7, oder das Protein wird über den Stopp hinaus
  gelesen (VDR, VEGFA). Welches Protein gemeint ist, lässt sich aus der Sequenz nicht entscheiden. Die
  Namen folgen wie in VEP dem CDS der Datenbank.

```sh
anno-wgs-validate protein gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chr1 40000 5 116
anno-wgs-validate protein gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chrM 20000 1 116
```
