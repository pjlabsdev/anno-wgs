# Entwicklungsverlauf bis 24.12.2026

Ausführliche Einträge mit allen Messungen, neueste oben. Neue Änderungen stehen auf Englisch im
[CHANGELOG](../CHANGELOG.md).

- `pack clinvar` packt in einem Durchgang auf allen Threads, statt auf einem Thread zu packen
  und dann alles noch einmal umzupacken. ClinVar 2026-12-21 (4.627.042 Zeilen), 4 Threads:
  3:02 min statt rund 14 min (alt unter Last eines zweiten Laufs gemessen), Speicher 2,5 statt
  4,0 GB, `clinvar.awt` byte-gleich. `ANNO_CLINVAR_DIREKT=0` nimmt den alten Weg.
- Datenpaket und ClinVar werden jetzt in reinem Rust geladen (src/netz.rs: ureq mit rustls und
  graviola, keine C-Bibliothek), curl oder wget sind nicht mehr nötig. ClinVar 2026-12
  (202,5 MB) byte-gleich zu curl, 2,6 gegen 2,5 bis 3,0 s. Programmdatei 48,5 statt 32,4 MB
  (mit Debug-Angaben). `ANNO_LADEN_RUST=0` lädt wie früher über curl oder wget.
- HCSQ verbindet jetzt auch Leserasterverschiebungen in verschiedenen Codons, die einander
  aufheben (bis 100 Basen Abstand, selbes Exon), mit allem dazwischen. HGDP+1KG chr16
  (ungesehen): 8.172 von 8.172 Fällen richtig, davon 8.045 nur über das Leseraster
  verbunden; Einzelangaben nach VEP-Regeln 0. Simuliert 52.004 von 52.004. HG002: 4 Fälle.
  `ANNO_HCSQ_RASTER=0` stellt die alte Ausgabe byte-gleich her (HG002 md5 996c274b).
- Bericht: `rare_high` richtet sich nach der gemeinsamen Folge (HCSQ), wenn es sie auf jeder
  Kopie gibt. Sich aufhebende Rasterverschiebungen stehen nicht mehr unter hoher Wirkung.
  HG002: 15 statt 16 Varianten mit seltener hoher Wirkung (LILRB3 p.Tyr350Ter ist mit der
  Nachbarvariante im selben Codon ein Aminosäuretausch).
- Fehler behoben: der Bericht verglich die Probennummer in HCSQ mit dem Probennamen und
  zeigte gemeinsame Folgen deshalb nie an (Spalte `combined_effect_same_codon` der TSV, Zusatz in den Tabellen).
- Handbuch und README auf Englisch (`*.md`), Deutsch als zweite Fassung (`*.de.md`). Ein Test
  hält Aufbau, Zahlen und Links beider Sprachen gleich. Der MCP-Server liefert beide.
- Der Bericht nennt unter „Geprüft“ auch die Messung der HCSQ mit Indels und MNVs.
- Meldungen des Programms auf Englisch, mit Deutsch als zweiter Sprache: Aufrufzeilen,
  Fehler mit "what to do", Fortschritt und Abschlusszeile. `ANNO_LANG=de` (oder `LANG`
  auf Deutsch) zeigt sie auf Deutsch. Protokoll und Entscheidungen sind immer englisch.
  Ergebnis-VCF, JSON-Schlüssel und Fehlercodes bleiben gleich (HG002 ganz byte-gleich, md5 996c274b).
- Funktionsgrafik `docs/ablauf.html` (Englisch) und `docs/ablauf.de.html` (Deutsch).
  `tests/ablauf.rs` prüft Pfeile, Boxen, Zahlen und beide Sprachen gegeneinander.
- HCSQ auch mit Indels und MNVs: Varianten im selben Codon auf demselben Haplotyp werden
  zu einem Allel zusammengesetzt und gemeinsam bewertet. HGDP+1KG chr19 (ungesehen): 138
  von 138 Fällen richtig, Einzelangaben nach VEP-Regeln 0 von 138; simuliert 9.453 von
  9.453. Prüfbefehl `anno-wgs-validate haplotyp-indel`. `ANNO_HCSQ_INDEL=0` stellt die
  alte Ausgabe byte-gleich her (HG002 md5 d14a517f).
- Prüfung auf GitHub: ein Lauf je Stand eines PR statt zwei, überholte Läufe enden selbst.
- Datenpaket laden: `anno-wgs paket laden ORDNER [--rsid] [--grch37]` holt das Paket
  nach dem eingebauten Manifest (Größe, SHA-256, Stand, Lizenz), in Stücken von
  500 MB, mit Fortsetzen und bis zu fünf Versuchen; `paket pruefen`, `paket liste`
  und `paket clinvar` (aktuelles ClinVar von NCBI). Neue Codes NW-E017 und NW-E018.
  `anno-wgs-paket manifest` baut das Manifest.
- Berichtsteil: `annotate --report` oder `anno-wgs report` schreibt
  `PREFIX.report.json` (`genome.report.v1`), `PREFIX.html` und `PREFIX.variants.tsv`:
  pathogene Varianten aus ClinVar, Gene der Liste ACMG SF v3.3, seltene Varianten mit
  hoher Wirkung, Zählungen je Folge und Häufigkeit. Gegen eine eigene Verknüpfung mit
  ClinVar (`anno-wgs-validate bericht`): 306.115 von 306.115 gefunden, 0 überzählig,
  Gen in 305.998 von 306.080 Fällen gleich. HG002 ganz 12 s. Ohne `--report`
  ändert sich nichts.
- Fehlercodes heißen jetzt `NW-E…` statt `AW-E…`, weil apoe-wgs `AW-E…` seit seiner
  Version 1.0.0 benutzt. Die Nummern bleiben.
- GRCh37 (b37, hs37d5, hg19): das Build wird an den Längen der Hauptchromosomen in
  der FASTA (`.fai`) und im VCF-Kopf (`##contig`) erkannt. CSQ, HGVSc und HGVSp
  laufen auf GRCh37 mit GENCODE v19, HGVSg mit den GRCh37-Kennungen
  (`NC_000021.8` usw.). gnomAD, ClinVar und rsIDs kommen aus denselben
  GRCh38-Paketen: jedes Allel wird mit der Kette `grch37_to_grch38.over.chain.gz`
  (im Paketordner oder `--kette`) übertragen, nur innerhalb eines lückenlosen
  Blocks auf einem Hauptchromosom, bei Indels mit dem ganzen Wiederholungsbereich
  (`ANNO_LIFT_WIEDERHOLUNG=0` schaltet das ab). Chromosomennamen `1`/`chr1` und
  `MT`/`chrM` werden angeglichen. Ein anderes Build, gemischte Contigs oder VCF und
  Referenz auf verschiedenen Builds brechen mit dem neuen Code NW-E016 ab
  (`ANNO_BUILD_PRUEFEN=0` schaltet die Prüfung ab, dann gilt GRCh38). GRCh38-Ausgabe
  HG002 byte-gleich (md5 d14a517f).
  - Übertragung gegen ClinVar (2018-10-28 GRCh37 gegen 2025-05-04 GRCh38, gleiche
    VariationID): 422.272 von 422.354 gleich, 53 anders (ClinVar hat die Allele neu
    geschrieben oder verortet, Referenz in beiden Builds gleich), 29 nicht übertragen.
    Die Wiederholungsprüfung verhindert einen falschen Fall und lässt 13 richtige weg.
  - HG002 GIAB v4.2.1 auf GRCh37 und GRCh38 annotiert: 4.038.374 Allele in beiden
    mit gleichen gnomAD-, ClinVar- und rsID-Werten, 0 verschieden; 6.939 nicht
    übertragen, 36.068 nur in der GRCh37-Wahrheit. HG002 GRCh37 ganz mit Grund- und
    rsID-Paket 47 s (Cloud, 4 Threads), Lift-Anteil kaum messbar.
  - CSQ gegen gnomAD v2.1.1 Exome (VEP 85, GENCODE v19), Schreibweisen von VEP 85
    angeglichen (`anno-wgs-validate vcf … 85`): chr21 Folgen 99,99 %, HGVSp
    99,99 %, Lage, Exon, Codons 100 %; Prüfsatz chr22 Folgen 99,99 %, HGVSp 99,99 %.
    HGVSc-Unterschiede liegen fast alle (chr22 27.683 von 28.095) auf Transkripten
    mit unvollständigem CDS-Anfang, die VEP 85 anders zählte.
  - HGVSg gegen ClinVar 2018 GRCh37 (CLNHGVS, alle Chromosomen): 385.254 gleich,
    43.686 anders geschrieben, 2 ohne HGVSg (maskierte Y-PAR-Basen N). Von den anders
    geschriebenen beschreiben 43.680 nach Einsetzen in die Referenz dieselbe Sequenz
    (ClinVar 2018 schrieb Basen hinter del/dup und verschob nicht nach 3');
    `anno-wgs-validate clinvar` zählt das jetzt mit.
- Validator: `liftover` (Übertragung gegen ClinVar derselben VariationID), `builds`
  (dieselbe Probe auf beiden Builds), `vcf … 85` (gnomAD v2.1.1), `clinvar` erkennt
  das Build an der Chromosomenlänge.
- Grundgerüst: Rust-Crate, CI für macOS, Linux und Windows, Lizenz, Zitierangaben.
- Folgen je Transkript nach den Regeln von Ensembl VEP 105 (`Regeln::V105`) und
  VEP 116 (`Regeln::V116`, Vorgabe): alle SO-Begriffe für kurze Varianten,
  EXON/INTRON, cDNA-/CDS-/Proteinposition, Aminosäuren, Codons, DISTANCE.
- HGVSc und HGVSp mit 3'-Verschiebung wie VEP, HGVSg nach HGVS-Empfehlung mit
  Wiederholungsschreibweise (`g.123CT[3]`), abschaltbar mit `ANNO_HGVSG_REPEAT=0`.
- `anno-wgs annotate`: VCF rein, VCF mit `INFO/CSQ` im VEP-Format raus
  (27 Felder, die ersten 22 wie VEP `--fields`), mehrere Threads.
- Ein- und Ausgabe über gc-io: VCF, VCF.gz (BGZF) und BCF, Format der Ausgabe
  nach Endung. Datensätze byte-gleich zur bisherigen Textausgabe (chr21,
  2.188.842 Zeilen); der Kopf bekommt wie bei htslib `##FILTER=<ID=PASS>`.
  Alter Weg mit `ANNO_GCIO=0`.
- Vorhandenes `INFO/CSQ` wird beim Annotieren ersetzt statt doppelt geschrieben
  (Kopf und Datensätze); zweimal annotieren ergibt dieselbe Datei. Zeilen ohne
  neue Annotation (symbolische Allele, Chromosom fehlt in der Referenz) verlieren
  ein altes CSQ, damit es nicht unter dem neuen Kopf falsch gelesen wird. Alter Weg
  mit `ANNO_CSQ_ERSETZEN=0` (chr21-Ausschnitt byte-gleich geprüft).
- Validator: `vergleich` bricht ab, wenn eine Datei mehr Zeilen hat (vorher
  schnitt `zip` still ab); `vcf` trennt mehrere ALT je Zeile und ordnet die
  CSQ-Einträge über ALLELE_NUM zu, liest auch unkomprimierte VCF und wertet „-“
  wie der VCF-Schreiber von VEP als leer. `vep`/`vcf` werten nur Zeilen des
  gewählten Chromosoms und zählen die übrigen. Selbstprüfung an 300.000
  chr21-Zeilen mit 100.878 mehrallelischen: alle Felder 100 %.
- `anno-wgs-paket gnomad`: gnomAD joint v4.1 auf die Felder des Datenpakets
  kürzen (chr21: 12.719.368 Varianten).
- `anno-wgs-validate` mit den Modi `vep` (gnomAD-CSQ), `vcf` (VEP-VCF),
  `vergleich` (zwei annotierte VCFs) und `clinvar` (CLNHGVS, MC).
- Abgleich gegen VEP 105 (gnomAD 4.1 Exome, GENCODE 39):
  - chr21 (Entwicklung): 2.188.842 Varianten, 17.865.009 Paare aus Variante und
    Transkript. Alle Felder 100 % gleich außer Consequence 99,9984 %: die 285
    Abweichungen sind reife miRNA, deren Koordinaten im GENCODE-GTF fehlen.
  - chr22 (Prüfsatz): 4.845.199 Varianten, 42.428.905 Paare. Alle Felder 100 %
    außer Consequence 99,9968 % (1.339, alle reife miRNA).
- Funde am Prüfsatz chr22, behoben, abschaltbar mit `ANNO_SEQEDITS=0` (vorher
  zusammen 81 Folgen-, 97 Aminosäure- und 69 HGVSp-Abweichungen in 21 Transkripten):
  - Selenocystein: Das Referenzpeptid trägt `U` an Sec-Positionen wie die
    SeqEdits im VEP-Cache (TXNRD2, SELENOO), auch an verschobenen Stellen für HGVSp.
  - Nicht-ATG-Start (GENCODE-Tag `non_ATG_start`): Met an Position 1 wie die
    SeqEdit `initial_met`.
  - `cds_start_NF` mit CTG/TTG an Codon 1: keine Umdeutung zu Met.
- Abgleich gegen VEP 116.3 (GTF-Modus, chr21, 17.867.266 Paare): alle Felder
  außer FLAGS ≥ 99,985 % gleich; 2.747 der 2.763 Abweichungen in Consequence,
  HGVSp und Amino_acids stimmen bei uns mit dem VEP-Cache überein, der Rest
  hängt an der UTR-Sequenz im GTF-Modus (`validation/results/vep116_chr21`).
- Ungesehen (eingefrorene Version f68331f, einmal gemessen): chr13 24.200.188
  Paare, chr17 115.179.000 Paare. Alle Felder 100 % außer Consequence
  (657 und 3.877, alle reife miRNA).
- ClinVar 2025-05-04, chr21, VEP 116.3 mit `--hgvsg` an derselben Wahrheit:
  396 Abweichungen (99,031 %), anno-wgs 17 (99,958 %), also 23-mal weniger
  (`validation/results/clinvar_hgvsg`, Modus `anno-wgs-validate hgvsg-vep`).
- ClinVar 2025-05-04, chr21: HGVSg 40.870 von 40.887 gleich (99,958 %). Die 17
  übrigen sind zusammengesetzte Wiederholungsangaben von ClinVar bei langen
  Einfügungen; unsere Angabe (`ins`) beschreibt dieselbe Variante.
- `anno-wgs-validate namen`: HGVSc/HGVSp gegen die ClinVar-Namen auf dem
  MANE-Transkript (RefSeq über MANE 0.95 auf Ensembl abgebildet). chr21,
  40.013 Namen: anno-wgs und VEP 116.3 gleich, HGVSc 99,420 % (174 der 232
  Reste: ClinVar-Wiederholungsschreibweise), HGVSp 99,189 %; die Reste sind
  ClinVar-Schreibweisen und RefSeq-Transkriptunterschiede
  (`validation/results/clinvar_namen`).
- Datenpaket gnomAD (Format AWGPAK1, `src/paket.rs`): gnomAD joint v4.1 exakt,
  nur Varianten mit AC>0, Spalten einzeln mit LZMA2 (reines Rust, lzma-rust2
  0.26.0). chr21: 9.825.090 Varianten in 70,3 MB (7,15 Byte je Variante),
  `anno-wgs-paket pruefen` liest jede Variante zurück, 0 Abweichungen.
  FAF95 wird als Abstand zu einer Näherung gespeichert (gnomAD rechnet sie mit
  einem anderen AN, nicht nachrechenbar), grpmax nachgerechnet mit Ausnahmen.
  Gruppen-AN nur bei Gruppen-AC>0.
- `anno-wgs annotate --gnomad <paket.agp>`: 15 INFO-Felder `gnomAD_*`
  (Number=A) je ALT, REF/ALT vorher wie gnomAD gekürzt; alte `gnomAD_*`-Felder
  werden ersetzt. Ohne die Option ist die Ausgabe unverändert.
- INFO/HCSQ: Liegen SNVs der ersten Probe im selben Codon auf demselben
  Haplotyp (homozygot oder gleich phasiert), schreibt anno-wgs die gemeinsame
  Wirkung (Codons, Aminosäuren, Folge, HGVSp); CSQ bleibt wie VEP. GIAB HG002:
  52 Fälle, anno-wgs HCSQ 52 richtig, VEP 116.3 0 richtig (Wahrheit aus
  Referenz und genetischem Code, `anno-wgs-validate haplotyp`,
  `validation/results/haplotyp_hg002`). HGDP+1KG phasiert (rund 4.100
  Menschen): chr21 15.998 Fälle, anno-wgs alle richtig, VEP 0; chr22
  (Prüfsatz) 5.128 Fälle, anno-wgs alle richtig, VEP 1
  (`validation/results/haplotyp_hgdp1kg`). Feld Sample: jede Probe der Datei.
  Zwei ALT an derselben Position auf einem Haplotyp: keine Angabe.
  Abschaltbar mit `ANNO_HAPLOTYP=0`.
- ClinVar im Datenpaket (Format AWGTAB1, `src/tabelle.rs`): Textfelder je
  Variante in Blöcken, Spalten einzeln mit LZMA2, Werte byte-genau. `anno-wgs-paket
  clinvar` packt die ClinVar-VCF (ID und ganzes INFO, REF/ALT wie gnomAD gekürzt),
  `clinvar-pruefen` liest jede Zeile zurück. ClinVar 2025-05-04: 3.497.846 Zeilen in
  112 MB, 0 Abweichungen.
- `anno-wgs annotate --clinvar <clinvar.awt>`: 9 INFO-Felder `ClinVar_*`
  (ID, CLNSIG, CLNREVSTAT, CLNDN, CLNSIGCONF, ONC, ONCREVSTAT, SCI, SCIREVSTAT),
  Number=A je ALT, Komma im Wert als `%2C`, mehrere ClinVar-Einträge eines
  Allels mit `&`. Ohne die Option ist die Ausgabe unverändert.
- `anno-wgs-paket zusammenfuegen`: gleichzeitig gepackte Teilpakete zu einem
  Paket (Blöcke unverändert kopiert; ein Teil allein ergibt dieselbe Datei
  byte-gleich). `pruefen` beginnt je Chromosom an dessen erstem Block, damit
  sich Chromosomen getrennt und gleichzeitig prüfen lassen.
- Ganzes Genom: gnomAD joint v4.1 mit 736.080.165 Varianten (AC>0) in 5,05 GB
  (6,9 Byte je Variante), jede Variante zurückgelesen, 0 Abweichungen;
  Grundpaket mit ClinVar und Transkripten 5,25 GB.
- gnomAD-Blöcke werden vor dem Nachschlagen auf allen Threads entpackt (je
  2.000 Zeilen). HG002 chr21 (55.210 Zeilen, ganzes GTF): 39,3 s auf 23,6 s,
  ohne gnomAD 20,4 s; Ausgabe byte-gleich. Alter Weg mit `ANNO_VORLADEN=0`.
- rsID-Zusatzpaket: `anno-wgs-paket dbsnp` packt dbSNP (RefSeq-Chromosomnamen,
  je ALT eine Zeile, REF/ALT wie gnomAD gekürzt) als AWGTAB1 mit Feld RS.
  `annotate --rsid <rsid.awt>` schreibt INFO/dbSNP (Number=A, mehrere mit `&`)
  und füllt eine leere ID-Spalte. AWGTAB1-Blöcke werden gleichzeitig gepackt,
  die Datei bleibt byte-gleich (dbSNP-Ausschnitt 10 Mio. Allele: 71 s auf 23 s).
  dbSNP 156: 1.287.648.045 Allele in 5,92 GB; `dbsnp-pruefen` liest jedes Allel
  zurück. ClinVar- und rsID-Blöcke werden wie gnomAD vorab gleichzeitig entpackt
  (HG002 chr21 mit Grundpaket und rsIDs: 70,6 s auf 30,7 s, byte-gleich; 55.799
  von 55.812 Allelen mit rsID). HG002 ganz (4.048.342 Zeilen, Cloud 4 Kerne):
  Grundpaket und rsIDs 11 min 24 s; 4.094.024 von 4.095.611 Allelen mit rsID,
  4.082.270 in gnomAD, 40.784 in ClinVar.
- `anno-wgs annotate --paket <ordner>`: Transkripte (`*.gtf.gz`),
  `gnomad.agp`, `clinvar.awt` und `rsid.awt` aus einem Ordner. `anno-wgs-paket transkripte`
  kürzt das GENCODE-GTF auf die Zeilen, die annotate liest (v49: 93 auf 84 MB).
- Paketformat 2 (AWGPAK2, AWGTAB2) mit eigenem Entropiecodierer (rANS, 4
  verschränkte Zustände, Ordnung 0 oder 1, reines Rust, src/rans.rs). Je
  Teilstrom wird der schnellste Codierer genommen, der höchstens 10 % (jetzt 60 %, siehe unten) größer ist
  als der kleinste (roh, rANS 0, rANS 1, LZMA2). gnomAD: Gruppen-AC/AN je Gruppe
  getrennt, varints in Byte-Ebenen; 41 Blöcke 1 % kleiner als AWGPAK1, Einträge
  gleich. rsID-Listen als Zahlen (Wiederholung der vorigen/vorletzten ID oder 4
  Bytes; mit „rs“ oder, wie im rsID-Paket, ohne): 20 dbSNP-Blöcke 6,04 → 5,51 MB,
  Nachschlagen je Block 25 → 7,6 ms. Neue Pakete werden in Format 2
  geschrieben, `ANNO_FORMAT2=0` schreibt Format 1 (byte-gleich); gelesen werden
  beide. `anno-wgs-paket umpacken` packt ein Paket ins Format 2 und vergleicht
  jeden Block (ClinVar: 3.497.846 Zeilen, 112 → 113 MB).
- Nachschlagen legt nur noch die Einträge an den gesuchten Positionen an; die
  übrigen werden nur überlesen. Je gnomAD-Block 43 ms (AWGPAK1) → 11 ms (AWGPAK2).
- Pipeline: die Threads arbeiten ganze Blöcke zu 20.000 Zeilen gleichzeitig ab
  (CSQ, HCSQ, gnomAD, ClinVar, rsIDs), das Hauptprogramm liest und lädt das
  nächste Chromosom, ein eigener Thread schreibt in Eingabereihenfolge. Pakete
  werden dafür nur lesend geöffnet (`Sicht`). HG002 chr21 mit allen Paketen
  byte-gleich; alter Weg mit `ANNO_PIPELINE=0`.
- Start: `anno-wgs-paket transkripte` behält nur die Attribute, die annotate
  liest (v49: 84 → 56 MB, entpackt 2,86 → 0,90 GB; alter Inhalt mit
  `ANNO_GTF_KURZ=0`), und das GTF wird je Gruppe von Chromosomen gleichzeitig
  gelesen (`ANNO_GTF_PARALLEL=0`: nacheinander). HG002 chr21 ohne Paket (unter
  Last) 27 s → 9 s, byte-gleich mit altem und neuem GTF. Das Paket-GTF ist BGZF
  (61 MB) und wird auf mehreren Threads entpackt (`ANNO_GTF_BGZF=0`: gzip).
- LZMA2 entpackt mit einem Wörterbuch nur so groß wie die Spalte (statt immer 4 MiB).
- gnomAD ganz ins Format 2 umgepackt: 736.080.165 Einträge, jeder Block
  geprüft, 5,05 → 5,01 GB; Grundpaket 5,18 GB. HG002 ganz mit Grundpaket und
  rsIDs (Cloud, 4 Kerne): 11 min 24 s → 5 min 14 s, Ausgabe byte-gleich
  (rsIDs noch ohne Zahlen-Codierer, siehe oben).
- rsIDs ins Format 2 mit Zahlen-Codierer umgepackt (1.287.648.045 Einträge,
  jeder Block geprüft, 5,92 → 5,39 GB). HG002 ganz mit Grundpaket und rsIDs:
  5 min 14 s → 3 min 00 s, byte-gleich. `ANNO_ZEIT=1` gibt die Rechenzeit je
  Schritt aus (HG002: CSQ 162 s, gnomAD 212 s, rsID 183 s, ClinVar 41 s,
  Anhängen 77 s, über alle Threads).
- gnomAD, ClinVar und rsIDs werden in einem Durchgang an die Zeile gehängt
  (vorher drei Mal zerlegt und neu gebaut), chr21 byte-gleich. ClinVar-Blöcke
  werden je 5 Mb einmal entpackt und von allen Threads geteilt.
- Format 2, Blöcke ab jetzt: gnomAD mit Gruppen-Bitfeld (nur Gruppen mit AC>0
  stehen in den Gruppen-Strömen; 61 Blöcke −2,2 %, Auszug −8 %); rsID- und
  ClinVar-Tabellen mit SNVs als ein Byte statt REF/ALT-Text (`ANNO_TAB_SNV=0`:
  wie vorher). Ältere Format-2-Blöcke bleiben lesbar.
- Codiererwahl mit Spielraum 1,6 statt 1,1 (mehr rANS, weniger LZMA2;
  `ANNO_SPIELRAUM=1.1` packt wie vorher): 61 gnomAD-Blöcke +4,3 % Größe,
  Auszug −32 %; 41 dbSNP-Blöcke mit SNV-Byte +1,5 % gegen vorher, Auszug
  1,03 → 0,33 s.
- CSQ schneller, byte-gleich (chr21): CSQ-Werte direkt in den Ausgabetext statt
  über 27 Einzeltexte (`ANNO_CSQ_DIREKT=0`), cDNA-Position für HGVSc als Zahl
  statt über Zwischentext und Exons ohne Sortieren, wenn sie geordnet
  vorliegen (`ANNO_CDNA_ZAHL=0`). chr21 callgrind: 14,2 → 10,8 Mrd. Befehle in
  annotate_line (−24 %).
- AF-Text mit einer Formatierung statt zwei (`ANNO_FMT6=0`: wie vorher; Test
  an 400.000 Werten gleich). rsID-Listen: die ID wird nur für gesuchte Zeilen
  gelesen (−6 % Befehle je Block).
- Alle Pakete mit den neuen Blöcken umgepackt, jeder Block geprüft: gnomAD
  5,01 → 5,22 GB, ClinVar 113 → 112 MB, rsIDs 5,39 → 5,44 GB; Grundpaket
  5,40 GB. HG002 ganz mit Grundpaket und rsIDs (Cloud, 4 Kerne): 3 min 00 s →
  1 min 56 s, byte-gleich. Rechenzeit über alle Threads: CSQ 153 s, gnomAD
  213 → 126 s, rsID 183 → 68 s, ClinVar 41 → 19 s, Anhängen 77 → 51 s.
- Eigener Speicherzuteiler (src/zuteiler.rs, reines Rust): kleine Blöcke bis
  512 Bytes kommen nach dem Freigeben in einen Vorrat je Thread und
  Größenklasse und werden von dort wieder ausgegeben, große gehen ans System
  (`ANNO_ZUTEILER=0`: kein Vorrat). HG002 ganz, je dreimal im Wechsel, Median:
  2 min 02 s → 1 min 54 s, Rechenzeit 7 min 16 s → 6 min 46 s (CSQ 159 → 129 s,
  Anhängen 54 → 41 s), byte-gleich.
- gnomAD-Auszug: Spalten ohne Zustand (Filter, AC, nhomalt, FAF, grpmax,
  Gruppen-AC bei Blöcken mit Bitfeld) werden für nicht gesuchte Einträge in
  einem Zug übersprungen statt einzeln gelesen (`ANNO_SPRINGEN=0`: wie
  vorher), 60 Blöcke −15 % Befehle. rANS Ordnung 0 ohne Prüfung je Wort, wenn
  genug Daten da sind (`ANNO_RANS_SCHNELL=0`), −6 % Befehle. HG002 ganz, je
  zweimal im Wechsel: gnomAD 141/133 → 121/118 s Rechenzeit, gesamt
  2:01/1:53 → 1:52/1:50, byte-gleich.
- LZMA-Packen mit Wörterbuch in Datengröße statt immer 4 MiB
  (`ANNO_WB_KLEIN=0`: wie vorher). Gepackte Bytes gleich, 4096er-gnomAD-Blöcke
  2,1x schneller gepackt (10,6 → 5,0 µs je Eintrag).
- Pakete zweigeteilt (`anno-wgs-paket zweiteilen`): gnomAD-Einträge mit
  AF ≥ 1e-4 bleiben in Blöcken zu 65.536 (`gnomad.agp`, 1,65 GB), alle
  anderen kommen in Blöcke zu 4096 (`gnomad.agp.selten`, 3,90 GB); rsIDs nach
  demselben Schlüssel (0,49 + 5,27 GB). HG002 trifft zu 99,7 % den häufigen
  Teil; der seltene wird nur blockweise an der gesuchten Stelle gelesen.
  Grundpaket 5,40 → 5,73 GB (unter 6 GB). `ANNO_SELTEN=0` lässt den seltenen
  Teil weg (nur zum Messen). HG002 ganz, 4 Threads, je dreimal warm, Median:
  1:32 → 1:10 (kalt 1:36 → 1:14), Rechenzeit 5:14 → 3:58 (gnomAD 100 → 27 s,
  rsID 59 → 11 s), byte-gleich. Gebündeltes paralleles Vorablesen der
  seltenen Blöcke wurde gemessen und verworfen (1:12 → 1:14).
- HGVSc und EXON/INTRON ohne `format!` gebaut (`ANNO_HGVSC_DIREKT=0`,
  `ANNO_NUM_DIREKT=0`: wie vorher). HG002 ganz, je dreimal im Wechsel,
  Median: CSQ 109 → 98 s Rechenzeit, 1:08,5 → 1:06,2, byte-gleich.
- Positionen (cDNA/CDS/Protein), cDNA-Text für HGVSc und Zahlenfelder ohne
  `format!` (unter `ANNO_NUM_DIREKT`); Exon-Reihenfolge je Transkript gemerkt
  und `genomic2cdna` per Halbierung (`ANNO_ORD_MERKEN=0`: wie vorher). chr21
  callgrind: HG002 ganz je dreimal im
  Wechsel: 1:04,4 → 1:03,5, Rechenzeit 3:38 → 3:36 (innerhalb der
  Messschwankung), byte-gleich.
- gnomAD-Frequenztexte (printf "%#.6g") ganzzahlig aus dem exakten Wert der
  Zahl statt über `format!` (`ANNO_FMT6_GANZ=0`: wie vorher); ein Test
  vergleicht 4,5 Mio. Werte mit `format!`. HG002 ganz je dreimal im Wechsel:
  Anhängen 56 → 51 s Rechenzeit, 1:06,3 → 1:05,0, byte-gleich.
- Breite Tabellenblöcke (ClinVar, ein Block über viele Mb) entpackt nur
  noch ein Thread; die anderen warten auf ihn statt denselben Block
  gleichzeitig ebenfalls zu entpacken (`ANNO_BREIT_EINMAL=0`: wie vorher).
  HG002 ganz je dreimal im Wechsel, Median: 1:05,5 → 0:58,8, Rechenzeit
  3:36 → 3:16, byte-gleich.
- Ausgabezeile in einem Zug gebaut (CSQ-Text nur einmal kopiert statt
  zweimal) und Transkriptname je CSQ-Eintrag ohne `format!`
  (`ANNO_ZEILE_DIREKT=0`: wie vorher). chr21 callgrind: memcpy 11 % und
  format 9 % der CSQ-Befehle. HG002 ganz auf einem langsameren Cloud-Rechner,
  je dreimal im Wechsel, Median: 1:14,7 → 1:09,0, Rechenzeit 4:19 → 4:01;
  in allen fünf Paaren (zwei Reihen) schneller, byte-gleich.
- `ANNO_GZ_STUFE` wählt die Stufe der BGZF-Ausgabe (Vorgabe 6 wie bisher).
  HG002 ganz: Stufe 6 1:06 (976 MB), 3 1:05 (1,14 GB), 1 0:59 (1,63 GB),
  entpackter Inhalt jeweils gleich.
- `anno-wgs-validate cds-filtern`: Mehrproben-Datei auf MANE-CDS-Positionen kürzen.
- Prüfcode `haplotyp`: Schlüssel Position und ALT (vorher las er bei
  aufgeteilten mehrallelischen Stellen nur eine Zeile, 5 Fälle auf chr22 galten
  fälschlich als fehlend).
- Tempo (Cloud, 2 Threads, unter Last): chr21 mit 2.188.842 Varianten in 59 s.
  VEP 116.3 braucht dafür mit 4 Prozessen rund eine Stunde.
- Regressionstests auf einem freien Ausschnitt von chr21 (GRCh38, GENCODE 39,
  gnomAD/VEP 105 als Sollwerte, ClinVar-HGVSg).
- Handbuch `docs/handbuch/` (modulare Seiten: Befehle `annotate`, `paket`,
  `validate`; alle Schalter `ANNO_*` mit Vorgabe und Messung; Formate
  Paketordner, AGP, AWT, Ausgabe; Verfahren CSQ, HCSQ, Zweiteilung, Tempo).
  `tests/handbuch.rs` prüft, dass alle Links auflösen und jeder Befehl und jede
  im Quelltext gelesene Umgebungsvariable eine Stelle im Handbuch hat.
- Protokoll `genome.log.v1` je Lauf (`PREFIX.log.jsonl` und `PREFIX.log.txt`,
  zeilenweise sofort geschrieben; `--log`, abschaltbar mit `ANNO_PROTOKOLL=0`):
  Kopf mit Version, Commit, Plattform, Parametern, gesetzten und allen
  Schaltern mit Vorgabe, Eingaben mit Größe und CRC-32; Schritte
  `transcripts`, `packs`, `annotate` mit Dauer, Spitzenspeicher und Zählungen,
  die aufgehen (Zeilen ein = aus, Allele annotiert + symbolisch übersprungen);
  Entscheidungen mit Grund (Paketdateien, HCSQ, Stufe der Ausgabe);
  Lebenszeichen alle 10 s mit Restzeit; Spur `--trace chr:pos,rsID`. Keine
  Genotypen und keine Ordner im Protokoll. Die VCF-Ausgabe bleibt byte-gleich
  (HG002 ganz md5 d14a517f…). Kosten auf HG002 ganz, je 3 Läufe abwechselnd:
  Median 66,4 s mit und 65,6 s ohne Protokoll (innerhalb der Streuung, Kopf
  mit Prüfsummen 0,1 s).
- Feste Fehlercodes `NW-E001` bis `NW-E099` mit Was, Ursache und was zu tun ist
  (`src/fehler.rs`, `docs/handbuch/fehler.md`, Test: jeder Code im Handbuch);
  falscher Aufruf endet mit Rückgabewert 2, sonst 1; Panics werden `NW-E099`.
- `anno-wgs diag PREFIX`: Diagnosepaket `PREFIX.diag.tar` (Protokoll und
  Version, keine Ergebnisse).
- `anno-wgs mcp`: MCP-Server über stdio für Claude und andere Agenten
  (`src/mcp.rs`, Handbuch `befehle/mcp.md`). Werkzeuge `run_start`,
  `run_status`, `run_cancel`, `result_read` (Filter Stelle, Bereich, rsID, Gen,
  Folge; CSQ nach Feldnamen zerlegt, nur Spalten 1 bis 8), `log_read`,
  `explain`, `version`; Ressourcen Handbuch und Protokolle. Nur lokal, keine
  Genotypen. `tests/mcp.rs` ruft jedes Werkzeug auf. Neue Abhängigkeit
  `serde_json` 1.0.154 (reines Rust, feste Version).
