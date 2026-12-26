# anno-wgs-validate

Messprogramm gegen unabhängige Wahrheiten und gegen VEP. Die Zahlen in PRs und Paper kommen aus diesen Befehlen; Ergebnisse unter `validation/results`.

| Befehl | Zweck |
|---|---|
| `vep <gtf> <fasta> <vep.txt.gz> <chrom> <105\|116> [unterschiede.tsv]` | CSQ gegen eine VEP-Ausgabe vergleichen |
| `vcf <gtf> <fasta> <datei.vcf.gz> <chrom> <105\|116\|85> [unterschiede.tsv]` | CSQ gegen VEP-Felder in einer VCF (z. B. gnomAD) vergleichen; `85` für gnomAD v2.1.1 auf GRCh37 (Regeln 105, Schreibweisen von VEP 85 angeglichen) |
| `protein <gtf> <fasta> <chrom> <anzahl> [saat] [116\|105] [fehler.tsv]` | HGVSc, HGVSp und Folge simulierter Varianten gegen die Sequenz selbst, ohne VEP: Variante in das Transkript einsetzen, übersetzen, vergleichen ([Verfahren](../verfahren/csq.de.md)) |
| `hgvs <gtf> <fasta> <chrom> <anzahl> [saat] [116\|105] [fehler.tsv]` | jeder HGVSc-, `n.`- und HGVSg-Name in Exon, Intron und UTR, Positionen, Codons, EXON/INTRON, Spleiß- und UTR-Folgen simulierter Varianten, am Genom zurückgelesen, ohne VEP ([Verfahren](../verfahren/csq.de.md)) |
| `spiegel <gtf> <fasta> <chrom> <anzahl> [saat] [116\|105] [faelle.tsv]` | Spiegelprobe: Chromosom, Transkripte und Varianten auf den Gegenstrang gedreht müssen dieselben Folgen und Namen ergeben |
| `sv <gtf> <fasta> <chrom> <anzahl> [saat] [faelle.tsv]` | Folgen simulierter [Strukturvarianten](../verfahren/strukturvarianten.de.md) gegen das neu zusammengesetzte Chromosom: mRNA ablesen, übersetzen, vergleichen; auch auf dem Gegenstrang |
| `wechsel <alt.vcf> <neu.vcf> [faelle.tsv]` | zwei Ausgaben von `annotate` zu derselben Eingabe: wie viele Varianten eine Folge mit IMPACT HIGH verlieren oder bekommen, je Einstufung in ClinVar |
| `clinvar ...` | HGVSg gegen ClinVar |
| `hgvsg-vep ...` | HGVSg von VEP gegen ClinVar |
| `namen ...` | HGVSc/HGVSp gegen ClinVar-Namen auf dem MANE-Transkript |
| `clinvar-lesen <hgvs4variation.txt.gz> <MANE.summary.txt.gz> <mane.gtf> <fasta> <annotiert.vcf> [faelle.tsv]` | alle ClinVar-Namen auf dem MANE-Transkript: den Namen von ClinVar und den von anno-wgs in die Sequenz einsetzen und entscheiden, welcher die Variante beschreibt |
| `haplotyp <proben.vcf.gz> <gtf> <fasta> <anno-wgs.vcf.gz> [vep.vcf] [faelle.tsv]` | [HCSQ](../verfahren/hcsq.de.md) aus SNVs gegen phasierte Haplotypen; Codons, in denen zusätzlich ein Indel oder MNV liegt, prüft `haplotyp-indel` |
| `haplotyp-indel <proben.vcf.gz> <gtf> <fasta> <anno-wgs.vcf.gz> [faelle.tsv]` | [HCSQ](../verfahren/hcsq.de.md) mit Indels und MNVs: Varianten in die mRNA einsetzen, Protein übersetzen und mit der HGVSp vergleichen |
| `bericht <PREFIX.variants.tsv> <probe.vcf.gz> <clinvar.vcf.gz> [abw.tsv]` | ClinVar-Funde des [Berichts](../formate/bericht.de.md) gegen die direkte Verknüpfung der Eingabe mit der ClinVar-VCF |
| `cds-filtern <ein.vcf.gz\|ein.bcf> <gtf> <aus.vcf>` | Mehrproben-Datei auf MANE-CDS-Positionen kürzen |
| `vergleich ...` | zwei annotierte Dateien vergleichen |
| `builds <kette> <grch37.fasta> <anno37.vcf.gz> <anno38.vcf.gz> [abw.tsv]` | dieselbe Probe auf GRCh37 und GRCh38 annotiert: gnomAD-, ClinVar- und rsID-Werte je übertragenem Allel vergleichen |
| `liftover <kette> <grch37.fasta> <clinvar37.vcf.gz> <clinvar38.vcf.gz> [abw.tsv]` | Übertragung GRCh37→GRCh38 gegen ClinVar derselben VariationID ([GRCh37](../verfahren/grch37.de.md)) |

Die genauen Argumente nennt der jeweilige Befehl, wenn sie fehlen.
