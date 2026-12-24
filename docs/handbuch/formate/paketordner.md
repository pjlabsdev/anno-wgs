# Data pack folder

`anno-wgs annotate --pack <folder>` takes from the folder:

| File | Content |
|---|---|
| `*.gtf.gz` | GENCODE transcripts (the last by name if there are several) |
| `gnomad.agp` (+ `gnomad.agp.selten`) | [gnomAD pack](agp.md) |
| `clinvar.awt` | ClinVar [table](awt.md) |
| `rsid.awt` (+ `rsid.awt.selten`) | rsIDs from dbSNP 156 (delivered separately, not in the base pack) |
| `gencode.v19.*.gtf.gz` | GENCODE v19 transcripts for [GRCh37](../verfahren/grch37.md) |
| `grch37_to_grch38.over.chain.gz` | chain GRCh37→GRCh38 for gnomAD, ClinVar and rsIDs on GRCh37 |

The transcript file follows the build of the reference: files with `gencode.v19.` or `grch37` in the name are for GRCh37, all others for GRCh38. Files given on their own (`--gtf`, `--gnomad`, ..., `--chain`) come first. Base pack (GENCODE 49, gnomAD 4.1, ClinVar) as of 8 December 2026: 5.73 GB.
