# Zweiteilung häufig/selten

Eine Probe trifft fast nur häufige Varianten (HG002: 99,7 % der Allele haben gnomAD-AF ≥ 1e-4). `anno-wgs-paket zweiteilen` legt deshalb zwei Dateien an:

- `<datei>`: Einträge mit AF ≥ 1e-4 (gnomAD 91,1 Mio.) in Blöcken zu 65.536, beim Annotieren für die gesuchten Stellen entpackt.
- `<datei>.selten`: alle anderen in Blöcken zu 4096, nur blockweise an der gesuchten Stelle gelesen, wenn der häufige Teil die Variante nicht hat.

rsIDs werden nach demselben Schlüssel (Position, REF, ALT im häufigen gnomAD-Teil) geteilt. Alle Zeilen eines Schlüssels landen im selben Teil, deshalb ändert ein Zusammenstoß des Prüfschlüssels kein Ergebnis. Das Ergebnis ist byte-gleich zum ungeteilten Paket. Pakete und Tabellen öffnen `.selten` von selbst.
