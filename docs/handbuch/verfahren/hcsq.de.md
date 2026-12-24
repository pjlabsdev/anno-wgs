# Haplotyp-Folgen (HCSQ)

Liegen mehrere Varianten einer Probe im selben Codon auf demselben Haplotyp (homozygot oder gleich phasiert), ändern sie das Protein gemeinsam. Die Einzelangaben in `CSQ` sind dann fast immer falsch. anno-wgs schreibt dafür zusätzlich `INFO/HCSQ`; `CSQ` bleibt wie bei VEP.

## Felder

`Feature|Sample|Haplotype|Positions|Codons|Amino_acids|Consequence|HGVSp`, mehrere Angaben mit Komma getrennt. `Sample` zählt die Probenspalten ab 1, `Haplotype` ist 1 oder 2, `Positions` sind die `POS` aller beteiligten Zeilen. Dieselbe Angabe steht an jeder dieser Zeilen.

## Verfahren

- Nur SNVs: die Basen werden im Codon ersetzt und das Codon übersetzt.
- Mit Indel oder MNV: alle Varianten, die über gemeinsame Codons zusammenhängen, werden zu einem Allel zusammengesetzt und wie eine einzelne Variante nach den VEP-Regeln bewertet. Beispiel: eine Löschung einer Base und eine Einfügung einer Base im selben Codon sind einzeln zwei Leserasterverschiebungen, zusammen ein Austausch einer Aminosäure.
- Heben sich die Varianten auf, steht `no_sequence_alteration`.

## Keine Angabe

- heterozygot ohne Phase oder in verschiedenen Phasenblöcken (`PS`)
- Varianten, die einander überlappen
- Indel oder MNV am Exonrand oder mit einem Partner jenseits des Introns
- eine Einfügung genau zwischen zwei Codons berührt keines von beiden

Zwei Leserasterverschiebungen in verschiedenen Codons, die einander aufheben, werden nicht verbunden.

## Schalter und Messung

`ANNO_HCSQ_INDEL=0` schreibt HCSQ nur aus SNVs, `ANNO_HAPLOTYP=0` gar keine. Messung mit [`anno-wgs-validate haplotyp` und `haplotyp-indel`](../befehle/validate.de.md) an phasierten Haplotypen aus HGDP+1KG und GIAB HG002.
