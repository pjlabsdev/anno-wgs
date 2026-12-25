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

## Ganz ClinVar, Name für Name in die Sequenz eingesetzt (Dezember 2026)

Ein Textvergleich sagt nur, ob beide Namen gleich geschrieben sind. `clinvar-lesen` setzt bei jedem
Unterschied beide Namen in die Sequenz ein und entscheidet, welcher die Variante der VCF beschreibt.

- Namen: ClinVar `hgvs4variation.txt.gz` vom 21.12.2026, alle RefSeq-NM der MANE-Tabelle 1.5,
  SNVs, Indels und MNVs mit bekannter Sequenz.
- Varianten: ClinVar-VCF GRCh38 vom 21.12.2026, annotiert mit GENCODE 49 auf den MANE-Transkripten.
- **DNA-Namen**: 4.691.282 verglichen, 4.649.047 gleich geschrieben. Von anno-wgs ist keiner falsch:
  Jeder ergibt eingesetzt genau die Variante der VCF, liegt am weitesten 3' und hat die richtige Form.

| Unterschied beim DNA-Namen | Anzahl |
|---|---|
| dieselbe Änderung, ClinVar als Wiederholung (`c.516TCCGGC[3]`) | 21.288 |
| ClinVar in alter Form (`delA`, `del20`) | 11.188 |
| dieselbe Änderung, ClinVar lässt sich weiter nach 3' schieben | 6.917 |
| ClinVar-Name beschreibt eine andere Änderung als die ClinVar-VCF | 1.356 |
| die VCF liegt nicht im Transkript | 628 |
| dieselbe Änderung, ClinVar in anderer Form (ins statt dup, delins statt inv und Ähnliches) | 528 |
| ClinVar nennt eine Stelle, die es so nicht gibt, oder schreibt sie nicht nach HGVS | 283 |
| ClinVar zählt die Mitte des Introns von hinten | 40 |
| Rest (ohne genaue Grenzen, beide gültig) | 7 |

- **Proteinnamen**: 3.683.281 verglichen, 3.496.842 gleich, 164.678 bis auf die Kurzform `fs`, 14.018
  nennen dasselbe Protein in anderer Schreibweise. Auch `p.Met1Val` statt `p.Met1?` (4.184),
  Wiederholungen (1.684) und der Stoppverlust ohne `ext` (1.219) sind nur Schreibweisen.
- Zweimal schreibt ClinVar einen unveränderten Stopp als `p.Asp213_Ter214=`, anno-wgs nennt keinen
  Namen, weil die Lage am weitesten 3' im 3'-UTR liegt. Sonst beschreibt kein ClinVar-Name das Protein,
  den anno-wgs verfehlt.
- Dieser Vergleich fand einen Fehler, den auch VEP hat: 46 Verdopplungen von mehr als 1000 Basen hießen
  Einfügung (`ANNO_HGVS_WEIT`).

Alle Klassen: `ganz.tsv`.

```sh
anno-wgs annotate --gtf mane.gtf --fasta Homo_sapiens_assembly38.fasta -i clinvar.vcf.gz -o clinvar.mane.vcf.gz
anno-wgs-validate clinvar-lesen hgvs4variation.txt.gz MANE.GRCh38.v1.5.summary.txt.gz mane.gtf Homo_sapiens_assembly38.fasta clinvar.mane.vcf.gz faelle.tsv
```
