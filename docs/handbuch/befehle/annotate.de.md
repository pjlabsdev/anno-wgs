# anno-wgs annotate

```sh
anno-wgs annotate --fasta <ref.fa> -i <ein.vcf[.gz]|ein.bcf> -o <aus.vcf[.gz]|aus.bcf|-> \
  [--paket <ordner>] [--gtf <gencode.gtf.gz>] [--gnomad <gnomad.agp>] \
  [--clinvar <clinvar.awt>] [--rsid <rsid.awt>] [--kette <chain.gz>] [--regeln 116|105] [--threads N] \
  [--log <prefix>] [--trace <chr:pos|rsID,...>] [--report] [--sample <name>]
anno-wgs report <aus.vcf.gz> [--sample <name>] [--prefix <prefix>] [--threads N]
anno-wgs diag <prefix>
anno-wgs --version
```

| Option | Bedeutung |
|---|---|
| `--fasta` | Referenz GRCh38 oder GRCh37 (FASTA mit `.fai`), Pflicht; das Build wird erkannt ([GRCh37](../verfahren/grch37.de.md)) |
| `-i`, `--input` | Eingabe VCF, VCF.gz (BGZF oder gewöhnliches gzip) oder BCF, Pflicht |
| `-o`, `--output` | Ausgabe nach Endung: `.bcf`, `.vcf.gz` (BGZF), sonst VCF; `-` = Standardausgabe. Entsteht als `<Ausgabe>.part` und wird umbenannt, wenn sie vollständig ist; darf nicht die Eingabe sein |
| `--paket` | [Datenpaket-Ordner](../formate/paketordner.de.md): Transkripte, gnomAD, ClinVar, rsIDs, soweit nicht einzeln angegeben |
| `--gtf` | GENCODE-Transkripte (GTF, auch gekürzt aus `anno-wgs-paket transkripte`) |
| `--gnomad` | [gnomAD-Paket](../formate/agp.de.md) |
| `--clinvar`, `--rsid` | [Tabellen](../formate/awt.de.md) |
| `--kette` | Kette GRCh37→GRCh38 (UCSC-Chain, gz); nur bei GRCh37 mit gnomAD, ClinVar oder rsIDs nötig |
| `--regeln` | Folgen wie VEP 116 (Vorgabe) oder VEP 105 |
| `--threads` | Arbeits-Threads (Vorgabe: alle Kerne) |
| `--log` | Präfix des [Protokolls](../formate/protokoll.de.md); Vorgabe: Ausgabe ohne `.vcf.gz`/`.bcf` (`aus.vcf.gz` → `aus.log.jsonl`, `aus.log.txt`); bei `-o -` nur mit `--log` |
| `--trace` | Stellen verfolgen (`chr17:43045712`, `rs80357906`, durch Komma getrennt; auch `ANNO_TRACE`): ihre fertigen Spalten 1 bis 8 kommen ins Protokoll |
| `--report` | nach dem Lauf [Berichtsteil, Ergebnisseite und Fundliste](../formate/bericht.de.md) schreiben |
| `--sample` | Probe für den Bericht (Vorgabe: die erste) |

Die englischen Namen `--pack`, `--chain` und `--rules` gelten ebenso.

Am Ende steht auf der Fehlerausgabe eine Zählung: Zeilen, annotierte und übersprungene Allele, CSQ-Einträge, Treffer in gnomAD, ClinVar und dbSNP, Laufzeit. Ein Hinweis davor nennt Zeilen ohne Annotation: REF passt nicht zur Referenz, Chromosom fehlt in der Referenz oder Zeile nicht lesbar. Mit `ANNO_ZEIT=1` kommt die Rechenzeit je Schritt dazu.

Was in die Ausgabe kommt: [Ausgabe-VCF](../formate/ausgabe.de.md). Jeder Lauf schreibt ein [Protokoll](../formate/protokoll.de.md); endet er mit Fehler, steht dort und auf der Fehlerausgabe ein [Fehlercode](../fehler.de.md).

## anno-wgs diag

`anno-wgs diag aus` packt `aus.log.jsonl`, `aus.log.txt` und die Programmversion in `aus.diag.tar`, zum Anhängen an eine Fehlermeldung. Das Paket enthält keine Ergebnisse und keine Genotypen; Pfade stehen darin nur als Dateinamen.
