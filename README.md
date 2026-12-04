# anno-wgs

Varianten-Annotation: Folgen auf Transkripte, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** Ensembl VEP, bcftools annotate, SnpEff

## Stand

In Entwicklung. Die Verfahren entstehen zuerst in Genome 4 und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

## Plan

- Transkript-Folgen (HGVS) gegen VEP 116 auf GIAB- und ClinVar-Stellen
- rsIDs, ClinVar-Bewertung und gnomAD-Häufigkeit aus lokalen Indexdateien
- Tempo-Ziel: ganzes Genom in Minuten statt Stunden

## Lizenz

MIT. Research use only.
