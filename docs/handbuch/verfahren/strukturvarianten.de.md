# Strukturvarianten

Symbolische Allele (`<DEL>`, `<DUP>`, `<INS>`, `<INV>`, `<CNV>`, `<CN0>`, `<CN2>` und höher) und Bruchpunkte (`N[chr2:321681[`, `N.`) bekommen wie jede andere Variante einen CSQ-Eintrag für jedes Transkript in bis zu 5000 Basen Abstand. `ANNO_SV=0` ([Schalter](../schalter.de.md)) lässt diese Zeilen ohne CSQ, ebenso `--rules 105`.

Das Ende steht in `INFO/END` oder, wenn es fehlt, in `INFO/SVLEN`. Ohne beides und hinter dem Ende des Chromosoms bekommt das Allel keine CSQ und zählt als [übersprungen](../formate/protokoll.de.md).

## Folgen

Die Folge sagt, was mit dem Transkript geschieht. `Allele` und `VARIANT_CLASS` nennen die Art wie VEP (`deletion`, `duplication`, `tandem_duplication`, `insertion`, `mobile_element_insertion`, `inversion`, `copy_number_variation`, `chromosome_breakpoint`).

| Ereignis | Folge |
|---|---|
| ganzes Transkript gelöscht oder verdoppelt | `transcript_ablation`, `transcript_amplification` |
| ganzes Transkript umgedreht | keine über die Art des Transkripts hinaus |
| Deletion | dieselbe wie bei ausgeschriebener Sequenz: Spleißstellen, Start, Stopp, Leseraster, HGVSc, HGVSp |
| Verdopplung im Transkript | ganze Exons im CDS: `inframe_insertion` oder `frameshift_variant`, dazu `feature_elongation`; bleibt eine heile Kopie der mRNA, nur der Ort |
| Verdopplung über ein Ende des Transkripts hinaus | nur der Ort, denn daneben bleibt eine ganze Kopie |
| Einfügung mit unbekannter Sequenz | im CDS `feature_elongation`, bei bekannter Länge auch `frameshift_variant`; an einer Spleißstelle wie ausgeschriebene Einfügungen |
| Inversion oder Bruchpunkt, der das Transkript zerschneidet | `feature_truncation` |
| Inversion oder Bruchpunktpaar in einem Intron | `intron_variant` |

- **Ungenaue Enden** (`INFO/IMPRECISE`): FLAGS nennt `imprecise`. Es gibt keinen HGVS-Namen, keine Position im Protein und keine Aussage zum Leseraster.
- **Spleißstelle doppelt**: Enthält eine Verdopplung die Grenze eines Exons und bleibt eine heile Kopie, steht eine zweite Spleißstelle neben der ersten. Die Folge ist dann nicht HIGH, und FLAGS nennt `splice_shifted` als Hinweis, dass die Zelle sie nutzen könnte.
- **Bericht**: Symbolische Allele stehen noch nicht im [Bericht](../formate/bericht.de.md), weil sich ohne Häufigkeiten nicht sagen lässt, ob eines selten ist. Sie zählen als nicht ausgewertet.

## Ausgeschriebene Indels

Zwei Punkte ändern auch lange Indels mit Sequenz, nur nach den Regeln 116:

- **Ganzes Exon gelöscht** (`ANNO_EXON_WEG`): Nimmt eine Deletion ein ganzes Exon mit, lässt aber die beiden Basen Intron daneben stehen, fehlt das Exon trotzdem. Die Folge nennt dann `splice_acceptor_variant` und `splice_donor_variant`. VEP nennt nur die Änderung im Exon.
- **Ganzes Exon verdoppelt** (`ANNO_EXON_DOPPELT`): Eine ausgeschriebene Einfügung ab 30 Basen, die ein ganzes Exon samt beiden Spleißstellen ein zweites Mal enthält, bekommt die Folge der Verdopplung. VEP beurteilt nur die Stelle, an der sie steht, meist `intron_variant`. Ist nur eine Grenze eines Exons doppelt, bleibt es bei der Folge wie in VEP, denn welche Spleißstelle die Zelle nutzt, ist offen.

## Unterschiede zu VEP 116

VEP rechnet Strukturvarianten auf einem eigenen, gröberen Weg. Es nennt keine verlorenen Spleißstellen, gibt einer Inversion oder einem Bruchpunkt mitten im Gen die Wirkung MODIFIER und dehnt eine Einfügung um eine Base aus. EXON und INTRON bleiben dort bei großen Deletionen und Verdopplungen leer.

## Prüfung

`anno-wgs-validate sv` ([Befehl](../befehle/validate.de.md)) kommt ohne VEP aus. Es setzt simulierte Ereignisse in das Chromosom ein, liest die mRNA daraus ab wie die Zelle (vom Beginn des Transkripts, am Donor hinaus, am nächsten Akzeptor wieder hinein), übersetzt sie und vergleicht Protein und Spleißverbindungen mit der Ausgabe. Jedes Ereignis wird auch auf dem Gegenstrang geprüft. Auf allen Chromosomen war von 960.213 Aussagen keine falsch; 40.865 Fälle lassen sich so nicht entscheiden (`validation/results/strukturvarianten`).
