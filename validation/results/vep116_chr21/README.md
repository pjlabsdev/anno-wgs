# anno-wgs annotate gegen VEP 116.3 (chr21)

- Eingabe: gnomAD 4.1 Exome chr21, 2.188.842 Varianten, 17.867.266 Paare.
- VEP 116.3 im GTF-Modus (`skripte/vep116.sh`), anno-wgs mit `--regeln 116`.
- Befehl: `anno-wgs-validate vergleich ex21.anno116.vcf ex21.vep116.vcf`

| Feld | ungleich | Anteil gleich |
|---|---|---|
| Allele, SYMBOL, Gene, Feature, BIOTYPE, EXON, INTRON, HGVSc, Positionen, ALLELE_NUM, DISTANCE, STRAND, VARIANT_CLASS | 0 | 100 % |
| Consequence | 106 | 99,9994 % |
| IMPACT | 59 | 99,9997 % |
| HGVSp | 2.655 | 99,9851 % |
| Amino_acids, Codons | 2 | 100,0000 % |
| FLAGS | 1.779.005 | 90,04 % |

Ursachen (jede Abweichung einzeln mit der VEP-105-Cache-Annotation aus gnomAD
abgeglichen):

- FLAGS: VEP setzt im GTF-Modus `cds_start_NF`/`cds_end_NF` nicht; anno-wgs
  liest sie aus den GENCODE-Tags wie der VEP-Cache.
- 2.747 der 2.763 Abweichungen in Consequence, HGVSp und Amino_acids: der Wert
  von anno-wgs ist gleich dem VEP-Cache (VEP 105). VEP im GTF-Modus kennt die
  NF-Tags nicht (start_lost an unvollständigen Starts) und liest die
  UTR-Sequenz anders als der Cache (Zahl nach `extTer`/`fsTer`, start_retained).
- 16 übrige: Leserasterverschiebung im Stoppcodon, wo die Regeln von VEP 116
  (`extTer`, `stop_retained`) greifen. Die Länge der Verlängerung hängt an der
  3'-UTR-Sequenz; anno-wgs zählt wie der Cache, VEP im GTF-Modus nicht.
- 2 Amino_acids/Codons (ENST00000618832, Deletion über ein Intron): VEP 116 im
  GTF-Modus lässt den Intronteil weg, der VEP-105-Cache und anno-wgs nicht.
  Offen, ob das eine Änderung in VEP 116 oder eine Eigenheit des GTF-Modus ist;
  klärbar erst mit dem VEP-116-Cache (pjs Mac).

Stand vor den eigenen Regeln: Heute weicht die Vorgabe dort ab, wo VEP nachweislich falsch liegt
([protein_unabhaengig](../protein_unabhaengig/README.md), [lage_unabhaengig](../lage_unabhaengig/README.md)).
Mit den Schaltern aus dem Handbuch auf 0 gilt die Tabelle weiter.
