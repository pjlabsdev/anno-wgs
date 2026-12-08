# anno-wgs-validate

Messprogramm gegen unabhängige Wahrheiten und gegen VEP. Die Zahlen in PRs und Paper kommen aus diesen Befehlen; Ergebnisse unter `validation/results`.

| Befehl | Zweck |
|---|---|
| `vep <gtf> <fasta> <vep.txt.gz> <chrom> <105\|116> [unterschiede.tsv]` | CSQ gegen eine VEP-Ausgabe vergleichen |
| `vcf <gtf> <fasta> <datei.vcf.gz> <chrom> <105\|116> [unterschiede.tsv]` | CSQ gegen VEP-Felder in einer VCF (z. B. gnomAD) vergleichen |
| `clinvar ...` | HGVSg gegen ClinVar |
| `hgvsg-vep ...` | HGVSg von VEP gegen ClinVar |
| `namen ...` | HGVSc/HGVSp gegen ClinVar-Namen auf dem MANE-Transkript |
| `haplotyp <proben.vcf.gz> <gtf> <fasta> <anno-wgs.vcf.gz> [vep.vcf] [faelle.tsv]` | [HCSQ](../verfahren/hcsq.md) gegen phasierte Haplotypen |
| `cds-filtern <ein.vcf.gz\|ein.bcf> <gtf> <aus.vcf>` | Mehrproben-Datei auf MANE-CDS-Positionen kürzen |
| `vergleich ...` | zwei annotierte Dateien vergleichen |

Die genauen Argumente nennt der jeweilige Befehl, wenn sie fehlen.
