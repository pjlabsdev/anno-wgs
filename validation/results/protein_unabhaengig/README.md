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
- Rund um Start- und Stoppcodon Deletionen und Verdopplungen von 1 bis 5 und 8 Basen an jeder Stelle
  von 6 Basen davor bis 6 dahinter, dazu Deletionen und Delins, die vom Codon über die Exongrenze in
  das Intron oder über das Transkript hinausreichen.
- Steht auf der Referenz ein Stopp mitten im CDS, alle neun SNVs in diesem Codon.
- „wie VEP“: dieselbe Version mit `ANNO_MT=0 ANNO_HGVSP_PROTEIN=0 ANNO_FOLGE=0 ANNO_HGVSC_ENDE=0
  ANNO_HGVSC_STOPP=0 ANNO_HGVSC_PHASE=0 ANNO_SPLEISS=0 ANNO_ALLEL_LINKS=0 ANNO_SPLEISS_LAGE=0
  ANNO_STOPP_GLEICH=0 ANNO_FOLGE_RAND=0 ANNO_HGVS_WEIT=0`, also die Regeln von VEP 116, geschrieben von anno-wgs.
- Alle Chromosomen dienten der Entwicklung: Jede gefundene Abweichung wurde angesehen und entweder im
  Programm oder, wenn die Regel zu streng war, im Prüfer behoben.

| Falsch / geprüft | chr1 bis 22, X, Y wie VEP | chr1 bis 22, X, Y | chrM wie VEP | chrM |
|---|---|---|---|---|
| HGVSp | 4.761.769 / 31.313.896 | 0 / 35.358.005 | 3.072 / 10.910 | 0 / 11.167 |
| HGVSp am Start | 3.905.692 / 5.390.912 | 0 / 9.404.303 |  |  |
| HGVSc | 549.854 / 78.131.510 | 0 / 78.127.993 | 338 / 22.004 | 0 / 22.004 |
| HGVSc, 3'-Regel | 1.001 / 73.758.884 | 0 / 74.265.567 | 0 / 16.984 | 0 / 17.322 |
| HGVSc nahe einem Transkriptende | 3.292.375 / 36.136.845 | 0 / 36.151.020 | 319 / 2.132 | 0 / 2.132 |
| HGVSc über ein Transkriptende | 9.444.513 / 13.825.988 | 0 / 13.892.286 | 545 / 813 | 0 / 819 |
| Folge am Start | 1.625.627 / 50.011.579 | 0 / 50.322.642 | 284 / 21.840 | 0 / 21.806 |
| Folge am Protein | 2.508.529 / 38.441.881 | 0 / 38.383.851 | 158 / 11.167 | 0 / 11.167 |
| Folge und HGVSp nahe einem Transkriptende | 207.113 / 2.793.277 | 0 / 2.890.740 | 676 / 3.807 | 0 / 4.057 |
| Start und Stopp über eine Exongrenze | 30.226.158 / 59.503.565 | 0 / 59.503.565 | 1.962 / 2.628 | 0 / 2.628 |
| Folge ohne Stoppcodon | 15.768 / 15.950.876 | 0 / 15.950.876 |  |  |
| Stopp mitten im CDS, SNV | 0 / 412 | 0 / 412 |  |  |
| Folge und Länge | 1.125.147 / 38.867.405 | 0 / 38.867.405 | 167 / 19.998 | 0 / 19.998 |
| HGVSp, CDS ohne einfachen Stopp | 388.371 / 3.212.429 | 7.596 / 3.050.526 | 3.286 / 11.032 | 0 / 11.057 |

Je Chromosom: `je_chromosom.tsv`.

- **HGVSp**: Transkripte mit genau einem Stopp am Ende des CDS. Zusammen mit chrM keiner von
  35.369.172 Namen falsch, nach den Regeln von VEP 4.764.841. Die
  meisten Varianten liegen absichtlich an Start- und Stoppcodons, das ist also nicht die Fehlerrate bei
  echten Varianten. Ein Teil davon ist nur die Zählweise von `extTer`: Nach HGVS ist
  die Zahl die Lage des neuen Stopps in der angehängten Folge, VEP nennt eins weniger.
- **Nahe an einem Transkriptende** fehlt der Name nach VEP-Regeln, wenn die Verschiebung über das Ende
  geht. **Über ein Ende**: VEP 116 schneidet die Variante ab und nennt eine kleinere Änderung. anno-wgs
  nennt sie nur, wenn es eine gleichwertige Lage ganz im Transkript gibt, sonst bleibt HGVSc leer.
- **Nicht geprüft** werden hier Namen von Intronbasen (`+`, `-`), das geschieht in
  [lage_unabhaengig](../lage_unabhaengig/README.md).
- **Offen**: 7.596 Proteinnamen in 61 Genen (`offene_gene.tsv`). Dort steht auf GRCh38 ein Stopp mitten im
  CDS, etwa in Riechrezeptoren, KIR2DS4 und CYP2D7, oder das Protein wird über den Stopp hinaus
  gelesen (VDR, VEGFA). Welches Protein gemeint ist, lässt sich aus der Sequenz nicht entscheiden. Die
  Namen folgen wie in VEP dem CDS der Datenbank.

```sh
anno-wgs-validate protein gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chr1 40000 5 116
anno-wgs-validate protein gencode.v49.annotation.gtf.gz Homo_sapiens_assembly38.fasta chrM 20000 1 116
```
