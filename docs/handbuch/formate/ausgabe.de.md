# Ausgabe-VCF

- `INFO/CSQ`: VEP-Format, 27 Felder je Transkript und Allel (die ersten 22 wie VEP `--fields`), ersetzt eine vorhandene CSQ-Angabe.
- `INFO/HCSQ`: Folgen mehrerer Varianten im selben Codon auf demselben Haplotyp ([HCSQ](../verfahren/hcsq.de.md)).
- `INFO/gnomAD_*`: 15 Felder (Number=A), AF als printf `%#.6g`, `.` ohne Treffer.
- `INFO/ClinVar_*`: 9 Felder (Number=A), nur wenn ein Allel in ClinVar steht.
- `INFO/dbSNP` und Spalte ID: rsIDs je Allel.

Der entpackte Inhalt hängt nicht von Thread-Zahl, gz-Stufe oder Betriebssystem ab.
