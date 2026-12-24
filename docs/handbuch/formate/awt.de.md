# Tabelle `.awt`

Kennung `AWGTAB1` oder `AWGTAB2`. Zeilen mit Chromosom, Position, REF, ALT und freien Feldern (ClinVar: ID und INFO; dbSNP: rsID-Liste), Byte für Byte erhalten. Format 2: Teilströme wie im [gnomAD-Paket](agp.de.md), A/C/G/T-SNVs als ein Code-Byte, rsID-Listen mit Rückbezug auf die vorige Zeile.

Blöcke über mehr als 5 Mb (ClinVar) werden ganz entpackt und zwischen den Threads geteilt; jeden Block entpackt nur ein Thread.
