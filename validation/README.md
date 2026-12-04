# Validierung

Hier stehen Datenlisten, Quellen der Wahrheit und die Befehle, mit denen jede
Zahl aus Paper, Release und PR nachgerechnet werden kann. Alle Zahlen kommen
aus `anno-wgs-validate` (Rust, `src/bin/anno-wgs-validate.rs`).

## Datensätze

| Zweck | Daten | Quelle |
|---|---|---|
| Entwicklung | chr21 | gnomAD 4.1 Exome (CSQ von VEP 105, Cache-Modus) |
| Prüfsatz | chr22 | gnomAD 4.1 Exome (CSQ von VEP 105, Cache-Modus) |
| ungesehen | chr13 und chr17 | gnomAD 4.1 Exome, einmal mit eingefrorener Version |
| VEP 116 | chr21 | VEP 116.3 aus den GitHub-Quellen, `--gtf` mit GENCODE 39 |
| unabhängige Wahrheit | ClinVar 2025-05-04 | `CLNHGVS` (genomisches HGVS) und `MC` (Folgen) |

- Referenz: GRCh38 (Broad `Homo_sapiens_assembly38.fasta`).
- Transkripte: GENCODE 39 (entspricht Ensembl 105, die Version der gnomAD-Annotation).
- gnomAD: `gs://gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chrN.vcf.bgz`,
  gestreamt nach CHROM POS REF ALT CSQ mit `skripte/gnomad_csq.sh`.
- gnomAD hat VEP als JSON gelesen und die CSQ-Zeichenkette selbst gebaut: Positionen
  `a-?` werden zu `a`, `?-b` und `-` zu leer. Der Validator schreibt unsere Werte
  im Modus `vep` genauso um (`gnomad_pos`).
- gnomAD lief mit `--minimal`; der Validator kürzt die Allele deshalb wie VEP.
- Der gnomAD-Cache enthält auch RefSeq-Transkripte (NM_, XM_, NR_). Die sind hier
  nicht im GTF und werden als „Transkript fehlt im GTF“ gezählt, nicht verglichen.

## Befehle

```sh
# Folgen und HGVS gegen gnomAD/VEP 105 (Entwicklung chr21, Prüfsatz chr22)
anno-wgs-validate vep gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta ex21.vep.tsv.gz chr21 105 unterschiede21.tsv
anno-wgs-validate vep gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta ex22.vep.tsv.gz chr22 105 unterschiede22.tsv

# Ausgabe von `anno-wgs annotate` gegen VEP 116 (beide VCF aus derselben Eingabe)
anno-wgs annotate --gtf gencode.v39.annotation.gtf.gz --fasta Homo_sapiens_assembly38.fasta -i ex21.vcf -o ex21.anno116.vcf --regeln 116
anno-wgs-validate vergleich ex21.anno116.vcf ex21.vep116.vcf unterschiede116.tsv

# ClinVar: HGVSg gegen CLNHGVS, Folgen gegen MC
anno-wgs-validate clinvar gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta clinvar_20250504.vcf.gz chr21 116 unterschiede_clinvar.tsv
```

VEP 116.3 wurde so aufgerufen (`skripte/vep116.sh`):

```sh
vep -i ex21.vcf --gtf g39.chr21.gtf.gz --fasta chr21.fa --vcf --hgvs --numbers --minimal \
  --allele_number --variant_class --fork 4 --buffer_size 5000 \
  --fields "Allele,Consequence,IMPACT,SYMBOL,Gene,Feature_type,Feature,BIOTYPE,EXON,INTRON,HGVSc,HGVSp,cDNA_position,CDS_position,Protein_position,Amino_acids,Codons,ALLELE_NUM,DISTANCE,STRAND,FLAGS,VARIANT_CLASS"
```

## Ergebnisse

Siehe `results/`. Jede Abweichung wird einzeln angesehen und einer Ursache
zugeordnet (Fehler bei uns, Grenzfall, Eingabedaten, Fehler der Wahrheit).
