# Protokoll `genome.log.v1`

Jeder Lauf von `anno-wgs annotate` schreibt neben die Ausgabe zwei Dateien mit demselben Inhalt, Zeile für Zeile sofort, damit auch ein abgebrochener Lauf lesbar bleibt:

- `PREFIX.log.jsonl`: ein JSON-Objekt je Zeile, für Programme
- `PREFIX.log.txt`: dieselben Ereignisse als Text, für Menschen

`PREFIX` ist die Ausgabe ohne `.vcf.gz`, `.vcf` oder `.bcf`, oder der Wert von `--log`. `ANNO_PROTOKOLL=0` schaltet das Protokoll ab; die VCF-Ausgabe ist mit und ohne Protokoll byte-gleich.

## Felder jeder Zeile

| Feld | Inhalt |
|---|---|
| `schema` | immer `genome.log.v1` |
| `seq` | laufende Nummer ab 1 |
| `t` | Sekunden seit Programmstart |
| `kind` | Art des Ereignisses (unten) |

## Arten

| `kind` | Felder | Wann |
|---|---|---|
| `header` | `tool`, `version`, `commit`, `platform` (`os`, `arch`, `cpus`), `mode`, `command` (nur Dateinamen), `parameters`, `environment_set` (gesetzte `ANNO_*`), `defaults` (jeder Schalter mit Vorgabe), `inputs` | einmal am Anfang |
| `decision` | `step`, `subject`, `decision`, `reason`, `values` | jede selbst getroffene Wahl: welche Paketdateien, HCSQ an oder aus, Stufe der Ausgabe |
| `begin` / `end` | `step`; bei `end` zusätzlich `seconds`, `peak_mb`, `counts` | Schritte `transcripts`, `packs`, `annotate` |
| `progress` | `step`, `done`, `total` (Basen der Hauptchromosomen), `eta_s`, `values` (`lines_read`, `at`) | höchstens alle 10 s |
| `trace` | `subject`, `what`, `values` | jede Ausgabezeile einer mit `--trace` verfolgten Stelle |
| `warn`, `note` | `step`, `text` | Hinweise |
| `error` | `code`, `message`, `what`, `cause`, `fix` | Abbruch mit [Fehlercode](../fehler.de.md) |
| `end_run` | `ok`, `seconds`, `peak_mb`, `outputs` | letzte Zeile |

`inputs` nennt für jede Eingabe `role` (`input`, `transcripts`, `reference`, `gnomad`, `clinvar`, `rsid`), `name`, `bytes` und `crc32`. Dateien über 256 MiB werden nur über die ersten und letzten 16 MiB geprüft (`crc32_scope`), damit Referenz und Pakete nicht zusätzlich ganz gelesen werden.

## Zählungen von `annotate`

`lines_in` = `lines_out` (sonst eine Warnung). `lines_without_reference` sind Zeilen auf Chromosomen, die die Referenz nicht kennt; sie gehen ohne CSQ weiter. Jedes Allel auf Zeilen mit Referenz ist entweder `alleles_annotated` oder `alleles_skipped_symbolic` (`*` oder eine Strukturvariante ohne bekanntes Ende); `alleles_structural` zählt die [Strukturvarianten](../verfahren/strukturvarianten.de.md) unter den annotierten. Dazu `csq_entries`, `hcsq`, `gnomad_hits`, `clinvar_hits`, `rsid_hits`.

## Datenschutz

Probenspalten und Genotypen stehen nie im Protokoll, auch nicht in `trace`-Zeilen (dort nur Spalten 1 bis 8). Pfade erscheinen nur als Dateinamen. `anno-wgs diag` packt nur Protokoll und Version.
