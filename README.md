# anno-wgs

Varianten-Annotation: Folgen auf Transkripte, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** Ensembl VEP, bcftools annotate, SnpEff

## Stand

In Entwicklung. Die Verfahren entstehen zuerst in Genome 4 und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

## Benutzung

```sh
anno-wgs paket laden annodaten            # einmalig, 5,7 GB; rsIDs mit --rsid, GRCh37 mit --grch37
anno-wgs annotate --paket annodaten --fasta GRCh38.fa -i ein.vcf.gz -o aus.vcf.gz --report
```

`--report` schreibt dazu [Berichtsteil, Ergebnisseite und Fundliste](docs/handbuch/formate/bericht.md): pathogene Varianten aus ClinVar, Gene der Liste ACMG SF v3.3 und seltene Varianten mit hoher Wirkung. Das [Datenpaket](docs/handbuch/befehle/paketladen.md) wird mit Prüfsummen geladen, ein abgebrochener Download setzt fort.

GRCh38 und GRCh37 (b37, hs37d5, hg19) werden an den Chromosomenlängen erkannt. Auf GRCh37 laufen Folgen und HGVS mit GENCODE v19; gnomAD, ClinVar und rsIDs kommen aus denselben GRCh38-Paketen über die Kette GRCh37→GRCh38 (`--kette` oder im Paketordner), siehe [GRCh37](docs/handbuch/verfahren/grch37.md).

Das gnomAD-Paket selbst bauen (exakt, gnomAD joint v4.1, Format in `src/paket.rs`):

```sh
anno-wgs-paket gnomad gnomad.joint.v4.1.sites.chr21.vcf.bgz chr21.tsv
anno-wgs-paket packen gnomad.agp chr1.tsv.gz … chrY.tsv.gz
anno-wgs-paket pruefen gnomad.agp chr1.tsv.gz … chrY.tsv.gz
```

## Ablauf

Wie das Programm arbeitet, als Schaltbild: [English](docs/ablauf.html), [Deutsch](docs/ablauf.de.html).

## Handbuch

Alle Befehle, Schalter (`ANNO_*`), Dateiformate und Verfahren: [docs/handbuch/index.md](docs/handbuch/index.md). Ein Test (`tests/handbuch.rs`) prüft, dass jeder Befehl und jede Umgebungsvariable dort steht und alle Links auflösen.

## Plan

- Transkript-Folgen (HGVS) gegen VEP 116 auf GIAB- und ClinVar-Stellen
- rsIDs, ClinVar-Bewertung und gnomAD-Häufigkeit aus lokalen Indexdateien
- Tempo-Ziel: ganzes Genom in Minuten statt Stunden

## Lizenz

MIT. Research use only.
