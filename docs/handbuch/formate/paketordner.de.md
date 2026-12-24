# Datenpaket-Ordner

`anno-wgs annotate --paket <ordner>` nimmt aus dem Ordner:

| Datei | Inhalt |
|---|---|
| `*.gtf.gz` | GENCODE-Transkripte (die letzte nach Name, wenn mehrere) |
| `gnomad.agp` (+ `gnomad.agp.selten`) | [gnomAD-Paket](agp.de.md) |
| `clinvar.awt` | ClinVar-[Tabelle](awt.de.md) |
| `rsid.awt` (+ `rsid.awt.selten`) | rsIDs aus dbSNP 156 (getrennt geliefert, liegt nicht im Grundpaket) |
| `gencode.v19.*.gtf.gz` | GENCODE-v19-Transkripte für [GRCh37](../verfahren/grch37.de.md) |
| `grch37_to_grch38.over.chain.gz` | Kette GRCh37→GRCh38 für gnomAD, ClinVar und rsIDs bei GRCh37 |

Die Transkriptdatei richtet sich nach dem Build der Referenz: Dateien mit `gencode.v19.` oder `grch37` im Namen gelten für GRCh37, alle anderen für GRCh38. Einzeln angegebene Dateien (`--gtf`, `--gnomad`, ..., `--kette`) gehen vor. Grundpaket (GENCODE 49, gnomAD 4.1, ClinVar) Stand 8. Dezember 2026: 5,73 GB.
