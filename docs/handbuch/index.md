# Handbuch anno-wgs

anno-wgs annotiert Varianten aus VCF/BCF lokal, ohne Netz: Folgen auf Transkripte nach den Regeln von Ensembl VEP (CSQ), HGVS, Haplotyp-Folgen (HCSQ), gnomAD-Häufigkeiten, ClinVar und rsIDs aus dbSNP. Research use only.

## Befehle

- [annotate](befehle/annotate.md): VCF annotieren
- [paket](befehle/paketladen.md): Datenpaket laden, prüfen, ClinVar erneuern
- [mcp](befehle/mcp.md): MCP-Server für Claude und andere Agenten
- [anno-wgs-paket](befehle/paket.md): Datenpakete bauen, prüfen, umpacken, zweiteilen
- [anno-wgs-validate](befehle/validate.md): gegen VEP, ClinVar und Haplotyp-Wahrheit messen

## Formate

- [Datenpaket-Ordner](formate/paketordner.md)
- [gnomAD-Paket `.agp`](formate/agp.md)
- [Tabelle `.awt` (ClinVar, rsIDs)](formate/awt.md)
- [Ausgabe-VCF](formate/ausgabe.md)
- [Berichtsteil und Ergebnisseite](formate/bericht.md)
- [Protokoll `genome.log.v1`](formate/protokoll.md)

## Verfahren

- [Folgen und HGVS (CSQ)](verfahren/csq.md)
- [Haplotyp-Folgen (HCSQ)](verfahren/hcsq.md)
- [Zweiteilung häufig/selten](verfahren/zweiteilung.md)
- [Tempo: Pipeline und Messung](verfahren/tempo.md)
- [GRCh37: Erkennung und Übertragung nach GRCh38](verfahren/grch37.md)

## Fehler

- [Fehlercodes `NW-E…`](fehler.md)

## Schalter

- [Umgebungsvariablen `ANNO_*`](schalter.md)
