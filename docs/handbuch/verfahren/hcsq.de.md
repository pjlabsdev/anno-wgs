# Haplotyp-Folgen (HCSQ)

Liegen mehrere Varianten einer Probe im selben Codon auf demselben Haplotyp (homozygot oder gleich phasiert), ändern sie das Protein gemeinsam. Dasselbe gilt für zwei Leserasterverschiebungen auf einem Haplotyp, von denen die zweite das Raster wieder herstellt. Die Einzelangaben in `CSQ` sind dann fast immer falsch. anno-wgs schreibt dafür zusätzlich `INFO/HCSQ`; `CSQ` bleibt wie bei VEP.

## Felder

`Feature|Sample|Haplotype|Positions|Codons|Amino_acids|Consequence|HGVSp`, mehrere Angaben mit Komma getrennt. `Sample` zählt die Probenspalten ab 1, `Haplotype` ist 1 oder 2, `Positions` sind die `POS` aller beteiligten Zeilen. Dieselbe Angabe steht an jeder dieser Zeilen.

## Verfahren

- Nur SNVs: die Basen werden im Codon ersetzt und das Codon übersetzt.
- Mit Indel oder MNV: alle Varianten, die über gemeinsame Codons zusammenhängen, werden zu einem Allel zusammengesetzt und wie eine einzelne Variante nach den VEP-Regeln bewertet. Beispiel: eine Löschung einer Base und eine Einfügung einer Base im selben Codon sind einzeln zwei Leserasterverschiebungen, zusammen ein Austausch einer Aminosäure.
- Rasterverschiebungen in verschiedenen Codons: folgt auf eine Verschiebung auf demselben Haplotyp eine, die das Leseraster wieder herstellt, gelten beide und alles dazwischen als ein Allel. Die nächste Verschiebung darf höchstens 100 Basen entfernt sein und muss im selben Exon liegen. Beispiel: ZFPM1 (chr16), eine von zwei Fassungen bei den meisten Menschen; einzeln sieht jede Löschung wie der Verlust des Gens aus, zusammen tauschen sie zwei Aminosäuren gegen eine.
- Heben sich die Varianten auf, steht `no_sequence_alteration`.

## Keine Angabe

- heterozygot ohne Phase oder in verschiedenen Phasenblöcken (`PS`)
- Varianten, die einander überlappen
- Indel oder MNV am Exonrand oder mit einem Partner jenseits des Introns
- eine Einfügung genau zwischen zwei Codons berührt keines von beiden, außer sie gehört zu einem wieder hergestellten Leseraster
- Rasterverschiebungen, die mehr als 100 Basen auseinander oder in verschiedenen Exons liegen

## Schalter und Messung

`ANNO_HCSQ_RASTER=0` verbindet Varianten nur über gemeinsame Codons, `ANNO_HCSQ_INDEL=0` schreibt HCSQ nur aus SNVs, `ANNO_HAPLOTYP=0` gar keine. Messung mit [`anno-wgs-validate haplotyp` und `haplotyp-indel`](../befehle/validate.de.md) an phasierten Haplotypen aus HGDP+1KG und GIAB HG002: 8.172 von 8.172 Fällen mit Indels oder MNVs richtig auf chr16 (ungesehen).
