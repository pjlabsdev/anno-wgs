# HGVSg gegen ClinVar CLNHGVS (chr21)

- Wahrheit: ClinVar 2025-05-04, `CLNHGVS` (genomisches HGVS, von ClinVar/NCBI
  berechnet, unabhängig von VEP), alle 40.887 Einträge auf chr21.
- VEP 116.3 mit `--hgvsg` (`skripte/vep116_hgvsg.sh`), anno-wgs Vorgabe.

| | gleich | ungleich | Anteil gleich |
|---|---|---|---|
| VEP 116.3 | 40.491 | 396 | 99,031 % |
| anno-wgs | 40.870 | 17 | 99,958 % |

anno-wgs hat 23-mal weniger Abweichungen. Ursachen:

- VEP: 394 der 396 sind Wiederholungen, die HGVS als `[n]` schreibt
  (z. B. `g.14109089GA[1]`); VEP schreibt dafür `del`/`dup`. Die übrigen 2
  sind lange Einfügungen mit N, für die VEP kein HGVSg ausgibt.
- anno-wgs: 17 zusammengesetzte Wiederholungsangaben bei langen Einfügungen;
  unsere Angabe (`ins`) beschreibt dieselbe Variante.

Befehle:

```sh
anno-wgs-validate hgvsg-vep cv21.vep116.vcf
anno-wgs-validate clinvar gencode.v39.annotation.gtf.gz Homo_sapiens_assembly38.fasta clinvar_20250504.vcf.gz chr21 116
```
