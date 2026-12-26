# Handbuch anno-wgs

anno-wgs annotiert Varianten aus VCF/BCF lokal, ohne Netz: Folgen auf Transkripte nach den Regeln von Ensembl VEP (CSQ), HGVS, Haplotyp-Folgen (HCSQ), gnomAD-Häufigkeiten, ClinVar und rsIDs aus dbSNP. Research use only.

[English version](index.md)

## Befehle

- [annotate](befehle/annotate.de.md): VCF annotieren
- [paket](befehle/paketladen.de.md): Datenpaket laden, prüfen, ClinVar erneuern
- [mcp](befehle/mcp.de.md): MCP-Server für Claude und andere Agenten
- [anno-wgs-paket](befehle/paket.de.md): Datenpakete bauen, prüfen, umpacken, zweiteilen
- [anno-wgs-validate](befehle/validate.de.md): gegen VEP, ClinVar und Haplotyp-Wahrheit messen

## Formate

- [Datenpaket-Ordner](formate/paketordner.de.md)
- [gnomAD-Paket `.agp`](formate/agp.de.md)
- [Tabelle `.awt` (ClinVar, rsIDs)](formate/awt.de.md)
- [Ausgabe-VCF](formate/ausgabe.de.md)
- [Berichtsteil und Ergebnisseite](formate/bericht.de.md)
- [Protokoll `genome.log.v1`](formate/protokoll.de.md)

## Verfahren

- [Folgen und HGVS (CSQ)](verfahren/csq.de.md)
- [Haplotyp-Folgen (HCSQ)](verfahren/hcsq.de.md)
- [Strukturvarianten](verfahren/strukturvarianten.de.md)
- [Zweiteilung häufig/selten](verfahren/zweiteilung.de.md)
- [Tempo: Pipeline und Messung](verfahren/tempo.de.md)
- [GRCh37: Erkennung und Übertragung nach GRCh38](verfahren/grch37.de.md)

## Fehler

- [Fehlercodes `NW-E…`](fehler.de.md)

## Schalter

- [Umgebungsvariablen `ANNO_*`](schalter.de.md)
