# GRCh37

anno-wgs erkennt das Build an den Längen der Hauptchromosomen in der Referenz (`.fai`) und im VCF-Kopf (`##contig`). GRCh38 und GRCh37 (b37, hs37d5, hg19) werden angenommen; ein anderes Build, gemischte Contigs oder VCF und Referenz auf verschiedenen Builds brechen mit [NW-E016](../fehler.de.md) ab. Das erkannte Build steht als Entscheidung `build` im [Protokoll](../formate/protokoll.de.md).

## Was auf GRCh37 anders läuft

| Teil | GRCh37 |
|---|---|
| Transkripte | GENCODE v19 (dieselben Transkripte wie VEP für GRCh37), im Paketordner neben der GRCh38-Datei |
| CSQ, HGVSc, HGVSp | auf GRCh37 gerechnet, wie auf GRCh38 |
| HGVSg | RefSeq-Kennungen von GRCh37 (`NC_000001.10` …, `NC_000023.10`, `NC_000024.9`), MT `NC_012920.1` |
| gnomAD, ClinVar, rsIDs | dieselben GRCh38-Pakete; jedes Allel wird dafür mit der Kette `grch37_to_grch38.over.chain.gz` nach GRCh38 übertragen |
| Ausgabe | Koordinaten, REF und ALT bleiben auf GRCh37; nur die nachgeschlagenen Werte kommen von GRCh38 |

Chromosomen heißen in b37 `1`…`22`, `X`, `Y`, `MT`, in GENCODE `chr1`…`chrM`; anno-wgs gleicht die Namen an. Die hg19-chrM (16.571 bp) ist nicht die rCRS: Varianten darauf bekommen keine Transkripte und kein HGVSg.

## Übertragung nach GRCh38

Ein Allel wird nur übertragen, wenn es ganz in einem lückenlosen Block der Kette auf einem Hauptchromosom liegt. Bei Indels muss der ganze Wiederholungsbereich, in dem die Lücke wandern kann, in diesem Block liegen; sonst kann GRCh38 dort eine andere Wiederholungszahl haben, und dieselbe Variante hieße dort anders. Auf dem Minusstrang wird das Indel nach rechts geschoben, umgedreht und auf GRCh38 wieder links ausgerichtet. Pseudoautosomale Bereiche von chrY werden wie in gnomAD und ClinVar auf chrX gesucht.

Nicht übertragene Allele bekommen keine gnomAD-, ClinVar- und rsID-Werte; ihre Zahl steht im Protokoll (`lift_no_chain`, `lift_block_boundary`, `lift_alt_only`). `ANNO_LIFT_WIEDERHOLUNG=0` schaltet die Prüfung des Wiederholungsbereichs ab.

## Prüfung

`anno-wgs-validate liftover` überträgt jede ClinVar-Variante von GRCh37 (ClinVar 2018-10-28) und vergleicht sie mit derselben VariationID in ClinVar GRCh38 (2025-05-04): 422.272 von 422.354 gleich, 53 anders, 29 nicht übertragen. Die 53 sind Fälle, in denen ClinVar die Allele seit 2018 neu geschrieben hat (Referenz an der Stelle in beiden Builds gleich) oder die Variante neu verortet hat. Die Wiederholungsprüfung verhindert einen falschen Fall (chr2:31805878, GRCh38 hat dort ein G mehr) und lässt 13 richtige unübertragen.

HGVSg gegen ClinVar 2018 GRCh37 (`anno-wgs-validate clinvar`, alle Chromosomen): 385.254 gleich geschrieben, 43.686 anders geschrieben, davon 43.680 nach Einsetzen in die Referenz dieselbe Sequenz. CSQ gegen gnomAD v2.1.1 (VEP 85, `anno-wgs-validate vcf … 85`): Folgen und HGVSp auf chr21 und chr22 je 99,99 % gleich. Dieselbe Probe auf beiden Builds (`anno-wgs-validate builds`, HG002 GIAB v4.2.1): 4.038.374 Allele mit gleichen gnomAD-, ClinVar- und rsID-Werten, keines verschieden.
