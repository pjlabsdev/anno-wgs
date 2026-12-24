# Reife miRNA

Bis PR 10 fehlte `mature_miRNA_variant`: Die Lage der reifen miRNA steht im VEP-Cache, nicht im
GENCODE-GTF. Sie kommt jetzt aus den RefSeq-Annotationen von NCBI (frei, GRCh38
GCF_000001405.40-RS_2026_11 und GRCh37), eingebaut als `pakete/mirna.tsv`, erzeugt mit
`validation/skripte/mirna_tabelle.py`. Abweichungen der Folge gegen gnomAD 4.1 (VEP 105):

| Chromosom | Paare | vorher | jetzt |
|---|---|---|---|
| chr21 (Entwicklung) | 17.865.009 | 285 | 2 |
| chr22 (Prüfsatz) | 42.428.905 | 1.339 | 18 |
| chr13 | 24.200.188 | 657 | 0 |
| chr17 | 115.179.000 | 3.877 | 52 |
| chrX (erstmals) | 34.092.528 | | 50 |
| chrY (erstmals) | 512.671 | | 0 |

Alle übrigen Felder sind auf allen sechs Chromosomen gleich. Die verbleibenden Abweichungen liegen
in miRNA, die nur Ensembl führt (etwa ENST00000577708, ENST00000625572, ENST00000581165,
ENST00000611066), oder bei denen RefSeq und miRBase andere Grenzen nennen (MIR324, MIR196A1).

chrM (gnomAD 3.1 Genome, 15.275 Paare, mit `ANNO_MT=0`): 10 HGVSc am Ende des Chromosoms (VEP
verschiebt dort nicht nach 3', anno-wgs schon) und 1 Variante im Startcodon von MT-ND2: ATT wird
ATC. VEP nennt sie `start_lost`, ATC ist aber ebenfalls ein mitochondrialer Start.

GRCh37 gegen gnomAD 2.1.1 (VEP 85), chr21, 1.289.481 Paare: Folge 115 → 109 Abweichungen.
