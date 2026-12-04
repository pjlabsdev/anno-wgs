# HGVSc und HGVSp gegen ClinVar-Namen auf dem MANE-Transkript (chr21)

- Wahrheit: ClinVar `variant_summary` (GRCh38, Stand wie VCF 2025-05-04),
  Spalte Name `NM_x.v(GEN):c.… (p.…)`, von Einreichern und NCBI, unabhängig von VEP.
- Transkript: RefSeq-NM über MANE 0.95 (passt zu GENCODE 39) auf das
  Ensembl-Transkript abgebildet; verglichen wird der CSQ-Eintrag dieses ENST.
- Eingabe: alle 40.887 ClinVar-Einträge auf chr21 (einallelig), annotiert mit
  anno-wgs (Vorgabe) und mit VEP 116.3 `--hgvs` (`skripte/vep116_hgvsg.sh`).

| | anno-wgs | VEP 116.3 |
|---|---|---|
| ClinVar-Namen mit MANE-Paar | 40.013 | 40.013 |
| HGVSc gleich | 39.781 von 40.013 (99,420 %) | 39.781 von 40.013 (99,420 %) |
| davon ungleich, weil ClinVar `c.699ATC[1]` schreibt und wir `del`/`dup` | 174 | 174 |
| HGVSp gleich | 30.688 von 30.939 (99,189 %) | 30.688 von 30.939 (99,189 %) |
| davon ClinVar-Kurzform `p.Ile179fs` | 1.310 | 1.310 |

Die Zählung ist für beide gleich. Die Abweichungslisten unterscheiden sich nur
in 6 HGVSp-Einträgen bei Stopp-Verlust: die Länge in `extTer` hängt an der
3'-UTR-Sequenz, die VEP im GTF-Modus anders liest; ClinVar nennt dort kein `ext`.

Die übrigen Abweichungen sind Schreibweisen oder Transkriptunterschiede,
nicht Fehler eines der beiden Programme:

- HGVSc 58: Duplikationen in Introns ohne 3'-Verschiebung bei ClinVar
  (HGVS verlangt sie), Einfügungen an Exongrenzen, ein RefSeq-Transkript mit
  anderer Länge (NM_001379500.1, 9 Basen versetzt), 3 Stellen außerhalb des
  Ensembl-Transkripts, alte Form `delG`.
- HGVSp 251: `p.Met1Val` statt `p.Met1?` (47; HGVS empfiehlt `p.Met1?`),
  Stopp-Verlust ohne `ext` (ClinVar), `insTer` statt `Ter`, Wiederholungen
  `p.224EQS[1]`, dazu der versetzte RefSeq-Transkript.

Versuch Wiederholungsschreibweise auch in HGVSc (wie unser HGVSg): verworfen.
Die eingereichten ClinVar-Namen sind darin nicht einheitlich (gleicher Trakt
aus zwei Kopien einmal `del`, einmal `[1]`; Phase der Einheit vom 5'-Ende),
die Übereinstimmung fiel von 99,420 % auf 99,353 %.

Folgerung: ClinVar-Namen trennen anno-wgs nicht von VEP. Der Unterschied
liegt in HGVSg (`../clinvar_hgvsg`: 17 gegen 396 Abweichungen).

Befehle:

```sh
anno-wgs-validate namen variant_summary_grch38_chr13_17_21_22.tsv.gz MANE.GRCh38.v0.95.summary.txt.gz cv21.anno.vcf unterschiede_anno-wgs.tsv
anno-wgs-validate namen variant_summary_grch38_chr13_17_21_22.tsv.gz MANE.GRCh38.v0.95.summary.txt.gz cv21.hgvs116.vcf unterschiede_vep116.tsv
```
