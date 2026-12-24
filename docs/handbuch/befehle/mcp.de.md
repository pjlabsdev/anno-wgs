# anno-wgs mcp

```sh
anno-wgs mcp
```

Startet einen Model-Context-Protocol-Server über stdio (JSON-RPC 2.0, eine Nachricht je Zeile, Protokollversion 2025-06-18), damit Claude und andere Agenten anno-wgs bedienen können. Eintrag für Claude Desktop oder Claude Code:

```json
{"mcpServers": {"anno-wgs": {"command": "/pfad/zu/anno-wgs", "args": ["mcp"]}}}
```

Der Server arbeitet nur auf diesem Rechner: Er startet `anno-wgs annotate` als Kindprozess und liest Dateien; nichts geht ins Netz. Er zeigt dieselben Daten wie Ausgabe-VCF und [Protokoll](../formate/protokoll.de.md). Aus der Ausgabe gibt er nur die Spalten 1 bis 8 heraus, nie Probenspalten oder Genotypen. Die einzige ändernde Aktion ist `run_cancel`. Läufe, die der Server gestartet hat, enden mit ihm.

Ressourcen: alle Handbuchseiten (`anno-wgs://handbuch/<seite>`, deutsch mit `.de` am Ende) und die Protokolle der hier gestarteten Läufe.

## run_start

Startet [annotate](annotate.de.md). Argumente: `input`, `output`, `fasta` (Pflicht), `pack` (Paketordner), `gtf`, `gnomad`, `clinvar`, `rsid`, `rules` (`116` oder `105`), `threads`, `trace` (`chr:pos` oder rsIDs, durch Komma getrennt). Antwort: `run_id`, `prefix`, Pfad des Protokolls.

## run_status

Zustand (`running`, `finished`, `failed`, `cancelled`, `running or interrupted`), letzter Schritt, letztes Lebenszeichen mit Restzeit, Zählungen von `annotate` und der Fehler mit Code. Mit `run_id` oder mit `prefix` für jeden Lauf mit Protokoll.

## run_cancel

Hält einen vom Server gestarteten Lauf an. Die halbe Ausgabe bleibt liegen; das Protokoll endet ohne `end_run`.

## result_read

Sätze einer Ausgabe-VCF mit ihrer Annotation, nur Spalten 1 bis 8: `CSQ` und `HCSQ` je Transkript nach Feldnamen zerlegt, dazu `gnomAD_*`, `ClinVar_*`, `dbSNP`. Filter: `position` (`chr17:43045712`), `region` (`chr17:43044295-43125483`), `rsid`, `gene` (Symbol), `consequence` (SO-Begriff, z. B. `missense_variant`); höchstens `limit` Sätze (Vorgabe 20), `matched` nennt alle Treffer.

## log_read

Ereignisse aus `PREFIX.log.jsonl`, gefiltert nach `kind`, `step`, enthaltenem Text (`contains`) und `after_seq`; höchstens `limit` (Vorgabe 200), bei mehr Treffern die letzten.

## explain

Alles, was ein Lauf zu einer Stelle (`chr:pos` oder rsID) oder einer Entscheidung (`HCSQ`, `gnomad.agp`, `compression`) festgehalten hat: Entscheidungen mit Grund, Spur, Fehler und der annotierte Satz aus der Ausgabe.

## version

Version und Commit, Schema des Protokolls, CSQ- und HCSQ-Felder, unterstützte Regeln und jeder Schalter mit Vorgabe.
