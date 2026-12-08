# Datenpaket-Ordner

`anno-wgs annotate --paket <ordner>` nimmt aus dem Ordner:

| Datei | Inhalt |
|---|---|
| `*.gtf.gz` | GENCODE-Transkripte (die letzte nach Name, wenn mehrere) |
| `gnomad.agp` (+ `gnomad.agp.selten`) | [gnomAD-Paket](agp.md) |
| `clinvar.awt` | ClinVar-[Tabelle](awt.md) |
| `rsid.awt` (+ `rsid.awt.selten`) | rsIDs aus dbSNP 156 (getrennt geliefert, liegt nicht im Grundpaket) |

Einzeln angegebene Dateien (`--gtf`, `--gnomad`, ...) gehen vor. Grundpaket (GENCODE 49, gnomAD 4.1, ClinVar) Stand 8.12.2026: 5,73 GB.
