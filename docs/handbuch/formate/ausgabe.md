# Output VCF

- `INFO/CSQ`: VEP format, 27 fields per transcript and allele (the first 22 as VEP `--fields`), replaces an existing CSQ.
- `INFO/HCSQ`: consequences of several variants in the same codon on the same haplotype ([HCSQ](../verfahren/hcsq.md)).
- `INFO/gnomAD_*`: 15 fields (Number=A), AF as printf `%#.6g`, `.` without a hit.
- `INFO/ClinVar_*`: 9 fields (Number=A), only if an allele is in ClinVar.
- `INFO/dbSNP` and the ID column: rsIDs per allele.

The unpacked content does not depend on the number of threads, the gz level or the operating system.
