# Folgen und HGVS (CSQ)

Nachbildung der Regeln von Ensembl VEP 116 (Vorgabe) und 105 (`--regeln 105`): alle SO-Begriffe für kurze Varianten, EXON/INTRON, cDNA-/CDS-/Proteinposition, Aminosäuren, Codons, DISTANCE, HGVSc und HGVSp mit 3'-Verschiebung wie VEP, HGVSg nach HGVS-Empfehlung.

Wahrheit: gnomAD 4.1 Exome (VEP 105) für die Kern-CSQ, ClinVar-HGVSg und ClinVar-Namen für HGVS. Messung mit [anno-wgs-validate](../befehle/validate.de.md).

## Wo das Ergebnis von VEP 116 abweicht

Diese Punkte weichen mit Absicht ab, weil VEP dort falsch liegt. Jeder hat einen [Schalter](../schalter.de.md), der die Ausgabe von VEP herstellt; `--regeln 105` bildet VEP 105 bis auf den ersten und den letzten Punkt immer nach.

- **Mitochondrien** (`ANNO_MT`): VEP übersetzt Rasterverschiebungen, Verlängerungen und Verdopplungen auf chrM mit der Codontabelle des Zellkerns, das ergibt in vielen Namen eine falsche Aminosäure oder einen falschen Stopp. ATA, ATC, ATG und ATT gelten alle als Startcodon.
- **HGVSp von Indels und MNVs** (`ANNO_HGVSP_PROTEIN`): Der Name kommt aus dem Vergleich des Referenzproteins mit der übersetzten veränderten Sequenz, so wie HGVS ihn festlegt. VEP baut ihn aus den betroffenen Codons und nennt an Start und Stopp und nach manchen 3'-Verschiebungen unlesbare oder falsche Namen. Ein sofortiger Stopp steht als Austausch (`p.Cys335Ter`), ein verändertes Startcodon als `p.Met1?`, und die Zahl in `extTer` ist die Lage des neuen Stopps (VEP: eins weniger).
- **Folge an Start und Stopp** (`ANNO_FOLGE`): `start_lost`, `stop_lost`, `stop_gained` und `stop_retained_variant` von Indels und MNVs richten sich danach, was mit dem Protein geschieht.
- **HGVSc am Transkriptende** (`ANNO_HGVSC_ENDE`): Die 3'-Verschiebung endet an der letzten Base. VEP nennt keine HGVSc, wenn die Verschiebung weiter reichen würde, und bei manchen Einfügungen eine Base außerhalb des Transkripts. Eine Variante, die über das Transkript hinausreicht, schneidet VEP 116 ab, der Name beschreibt dann eine kleinere Änderung; hier bekommt sie nur eine HGVSc, wenn eine gleichwertige Lage ganz im Transkript liegt.
- **Stopp am Exonrand** (`ANNO_HGVSC_STOPP`): Endet das Stoppcodon genau am Exonende, heißt die Intronbase dahinter `c.1170+431`. VEP nennt sie `c.*431`, eine Stelle im 3'-UTR.
- **Falsche REF** (`ANNO_REF_PRUEFEN`): Eine Zeile, deren REF nicht zur Referenz passt, bekommt keine CSQ, und der Lauf endet mit einem Hinweis. VEP annotiert sie.

`mature_miRNA_variant` benutzt die Lage der reifen miRNA aus NCBI RefSeq (eingebaut, `ANNO_MIRNA`), weil sie im GENCODE-GTF fehlt.

Geprüft werden diese Regeln ohne VEP: `anno-wgs-validate protein` setzt simulierte Varianten in das Transkript ein, übersetzt es und vergleicht das Ergebnis mit Name und Folge. Auf allen Chromosomen ist von 9.257.762 Proteinnamen keiner falsch, wenn das Transkript genau einen Stopp am Ende des CDS hat; nach den Regeln von VEP sind es 22.046. In 53 Genen, etwa Riechrezeptoren, KIR2DS4 und CYP2D7, bleiben 2.805 Namen offen: Ihr CDS hat auf GRCh38 einen Stopp in der Mitte, und die Namen folgen wie in VEP dem CDS der Datenbank.
