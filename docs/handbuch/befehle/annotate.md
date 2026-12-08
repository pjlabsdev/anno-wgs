# anno-wgs annotate

```sh
anno-wgs annotate --fasta <ref.fa> -i <ein.vcf[.gz]|ein.bcf> -o <aus.vcf[.gz]|aus.bcf|-> \
  [--paket <ordner>] [--gtf <gencode.gtf.gz>] [--gnomad <gnomad.agp>] \
  [--clinvar <clinvar.awt>] [--rsid <rsid.awt>] [--regeln 116|105] [--threads N] \
  [--log <prefix>] [--trace <chr:pos|rsID,...>]
anno-wgs diag <prefix>
anno-wgs --version
```

| Option | Bedeutung |
|---|---|
| `--fasta` | Referenz GRCh38 (FASTA mit `.fai`), Pflicht |
| `-i`, `--input` | Eingabe VCF, VCF.gz oder BCF, Pflicht |
| `-o`, `--output` | Ausgabe nach Endung: `.bcf`, `.vcf.gz` (BGZF), sonst VCF; `-` = Standardausgabe |
| `--paket` | [Datenpaket-Ordner](../formate/paketordner.md): Transkripte, gnomAD, ClinVar, rsIDs, soweit nicht einzeln angegeben |
| `--gtf` | GENCODE-Transkripte (GTF, auch gekürzt aus `anno-wgs-paket transkripte`) |
| `--gnomad` | [gnomAD-Paket](../formate/agp.md) |
| `--clinvar`, `--rsid` | [Tabellen](../formate/awt.md) |
| `--regeln` | Folgen wie VEP 116 (Vorgabe) oder VEP 105 |
| `--threads` | Arbeits-Threads (Vorgabe: alle Kerne) |
| `--log` | Präfix des [Protokolls](../formate/protokoll.md); Vorgabe: Ausgabe ohne `.vcf.gz`/`.bcf` (`aus.vcf.gz` → `aus.log.jsonl`, `aus.log.txt`); bei `-o -` nur mit `--log` |
| `--trace` | Stellen verfolgen (`chr17:43045712`, `rs80357906`, durch Komma getrennt; auch `ANNO_TRACE`): ihre fertigen Spalten 1 bis 8 kommen ins Protokoll |

Am Ende steht auf der Fehlerausgabe eine Zählung: Zeilen, annotierte und übersprungene Allele, CSQ-Einträge, Treffer in gnomAD, ClinVar und dbSNP, Laufzeit. Mit `ANNO_ZEIT=1` kommt die Rechenzeit je Schritt dazu.

Was in die Ausgabe kommt: [Ausgabe-VCF](../formate/ausgabe.md). Jeder Lauf schreibt ein [Protokoll](../formate/protokoll.md); endet er mit Fehler, steht dort und auf der Fehlerausgabe ein [Fehlercode](../fehler.md).

## anno-wgs diag

`anno-wgs diag aus` packt `aus.log.jsonl`, `aus.log.txt` und die Programmversion in `aus.diag.tar`, zum Anhängen an eine Fehlermeldung. Das Paket enthält keine Ergebnisse und keine Genotypen; Pfade stehen darin nur als Dateinamen.
