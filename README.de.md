# anno-wgs

[English](README.md)

Varianten-Annotation: Folgen auf Transkripte, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** Ensembl VEP, bcftools annotate, SnpEff

## Stand

In Entwicklung, noch ohne Release. Gemessen (Einzelheiten in [`validation/results`](validation/results) und im [Handbuch](docs/handbuch/index.de.md)):

- **Tempo:** HG002 ganz, 4.048.342 Zeilen mit gnomAD, ClinVar und rsIDs, in etwa 1 Minute auf 4 Kernen.
- **Proteinnamen (HGVSp)**, geprüft durch Übersetzen der veränderten Sequenz, ohne VEP: 0 von 35.369.172 falsch auf allen Chromosomen (simulierte Varianten, die meisten absichtlich an Start- und Stoppcodons, wo VEP am häufigsten irrt); nach den Regeln von VEP 4.764.841 ([wo anno-wgs von VEP abweicht](docs/handbuch/verfahren/csq.de.md)).
- **Varianten, die zusammen wirken** ([HCSQ](docs/handbuch/verfahren/hcsq.de.md)), im selben Codon oder als Leserasterverschiebungen, die einander aufheben: 8.172 von 8.172 Fällen mit Indels oder MNVs richtig (HGDP+1KG, chr16, ungesehen); jede Variante einzeln nach den Regeln von VEP: 0.
- **GRCh37:** HG002 auf beiden Builds, 4.038.374 Allele mit gleichen gnomAD-, ClinVar- und rsID-Werten, keines verschieden.

## Benutzung

```sh
anno-wgs paket laden annodaten            # einmalig, 5,7 GB; rsIDs mit --rsid, GRCh37 mit --grch37
anno-wgs annotate --paket annodaten --fasta GRCh38.fa -i ein.vcf.gz -o aus.vcf.gz --report
```

Meldungen sind englisch, mit `ANNO_LANG=de` deutsch. `--report` schreibt dazu [Berichtsteil, Ergebnisseite und Fundliste](docs/handbuch/formate/bericht.de.md): pathogene Varianten aus ClinVar, Gene der Liste ACMG SF v3.3 und seltene Varianten mit hoher Wirkung. Das [Datenpaket](docs/handbuch/befehle/paketladen.de.md) wird mit Prüfsummen geladen, ein abgebrochener Download setzt fort.

GRCh38 und GRCh37 (b37, hs37d5, hg19) werden an den Chromosomenlängen erkannt. Auf GRCh37 laufen Folgen und HGVS mit GENCODE v19; gnomAD, ClinVar und rsIDs kommen aus denselben GRCh38-Paketen über die Kette GRCh37→GRCh38 (`--kette` oder im Paketordner), siehe [GRCh37](docs/handbuch/verfahren/grch37.de.md).

Das gnomAD-Paket selbst bauen (exakt, gnomAD joint v4.1, Format in `src/paket.rs`):

```sh
anno-wgs-paket gnomad gnomad.joint.v4.1.sites.chr21.vcf.bgz chr21.tsv
anno-wgs-paket packen gnomad.agp chr1.tsv.gz … chrY.tsv.gz
anno-wgs-paket pruefen gnomad.agp chr1.tsv.gz … chrY.tsv.gz
```

## Ablauf

Wie das Programm arbeitet, als Schaltbild: [English](docs/ablauf.html), [Deutsch](docs/ablauf.de.html).

## Handbuch

Alle Befehle, Schalter (`ANNO_*`), Dateiformate und Verfahren: [docs/handbuch/index.de.md](docs/handbuch/index.de.md). Ein Test (`tests/handbuch.rs`) prüft, dass jeder Befehl und jede Umgebungsvariable dort steht und alle Links auflösen.

## Lizenz

MIT. Research use only.
