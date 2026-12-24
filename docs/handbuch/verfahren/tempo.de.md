# Tempo: Pipeline und Messung

Lesen, Annotieren (Blöcke zu 20.000 Zeilen, mehrere Threads) und Schreiben laufen gleichzeitig; die Ausgabe bleibt in Eingabereihenfolge. Je Block werden nur die gnomAD-, ClinVar- und rsID-Einträge an den gesuchten Stellen entpackt.

HG002 ganz (4.048.342 Zeilen, Cloud 4 Kerne, Grundpaket und volle rsIDs, gz-Stufe 6): Stand 5. Dezember 2026 12:51, Stand 8. Dezember 2026 0:59, entpackte Ausgabe identisch. Jede Tempo-Änderung hat einen [Schalter](../schalter.de.md), der den alten Weg byte-gleich herstellt.
