# anno-wgs paket

Lädt, prüft und erneuert das Datenpaket. Jede Programmversion kennt ihr Paket: das eingebaute Manifest (`pakete/manifest.json`) nennt jede Datei mit Größe, SHA-256, Stand und Lizenz.

```sh
anno-wgs paket laden <ordner> [--rsid] [--grch37] [--ersetzen] [--quelle <url|ordner>] [--log <prefix>]
anno-wgs paket pruefen <ordner> [--rsid] [--grch37] [--schnell] [--json]
anno-wgs paket liste [--json]
anno-wgs paket clinvar <ordner> [--quelle <url|clinvar.vcf.gz>] [--log <prefix>]
```

Die englischen Namen gelten ebenso: `pack load`, `check`, `list`, `--replace`, `--source`, `--quick`.

| Gruppe | Inhalt | Größe |
|---|---|---|
| Grundpaket | GENCODE 49, ClinVar, gnomAD joint 4.1 | 5,73 GB |
| `--rsid` | rsIDs aus dbSNP 156 | 5,76 GB |
| `--grch37` | GENCODE 19 und die Kette GRCh37→GRCh38 | 24 MB |

## laden

- Holt nur, was fehlt. Vorhandene Dateien werden mit SHA-256 geprüft und bleiben.
- Große Dateien kommen in Stücken von 500 MB. Jedes Stück wird geprüft und angehängt; erst die ganze, geprüfte Datei bekommt ihren Namen. Bis dahin endet er auf `.laden`.
- Nach einem Abbruch setzt derselbe Befehl am letzten Byte fort. Während eines Laufs gibt es bis zu fünf Versuche je Stück.
- Eine Datei mit falschem Inhalt wird nicht ungefragt überschrieben (NW-E018), nur mit `--ersetzen`. Eine eigene ClinVar-Fassung bleibt.
- `--quelle` nimmt eine andere Adresse oder einen Ordner mit denselben Dateien (auch `ANNO_PAKET_QUELLE`).
- Das Programm lädt selbst über HTTPS, mit den Zertifikaten des Systems und dem Proxy aus `HTTPS_PROXY`. `ANNO_LADEN_RUST=0` nimmt stattdessen `curl` oder `wget`; ebenso Prozessoren ohne AES und AVX2. Übertragen wird nur die Anfrage nach den Paketdateien, nie Daten des Nutzers.
- Fortschritt mit Bytes und Restzeit steht im [Protokoll](../formate/protokoll.de.md) (`<ordner>/paket.log.jsonl` oder `--log`), Schritt `pack_download`.
- Rückgabe 0: vollständig und geprüft; 1: Fehler ([NW-E017, NW-E018](../fehler.de.md)).

Die Kette GRCh37→GRCh38 stammt von UCSC, ist nur für nichtkommerzielle Nutzung frei und wird von uns nicht verteilt: `--grch37` lädt sie direkt von ihrer Quelle (Hail). Für kommerzielle Nutzung braucht es eine Lizenz von UCSC (https://genome.ucsc.edu/license/).

## pruefen

Vergleicht den Ordner mit dem Manifest, mit `--schnell` nur die Größen. Rückgabe 0: vollständig. `--json` gibt `anno-wgs.pack_status.v1` aus: `complete`, `pack_version`, `bytes_needed`, `bytes_present`, `missing`, `mismatch` und je Datei `state` (`ok`, `missing`, `mismatch`, `own_version`), `release` und `license`.

## clinvar

Lädt das aktuelle ClinVar (GRCh38) von NCBI, oder nimmt eine Datei, und baut daraus `clinvar.awt`; jeder Block wird zurückgelesen. Der Stand steht in `clinvar.awt.stand.json` und im [Bericht](../formate/bericht.de.md).
