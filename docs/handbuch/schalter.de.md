# Umgebungsvariablen `ANNO_*`

Jede Tempo-Änderung hat einen Schalter, der den alten Weg herstellt; die Ausgabe ist dann byte-gleich. Sie dienen zum Messen und werden nach Bestätigung auf ungesehenen Daten im folgenden Release entfernt.

## Messung und Ausgabe

| Variable | Wirkung |
|---|---|
| `ANNO_ZEIT=1` | Rechenzeit je Schritt (CSQ, HCSQ, gnomAD, ClinVar, rsID, Anhängen) ausgeben |
| `ANNO_GZ_STUFE=<0-9>` | Stufe der BGZF-Ausgabe (Vorgabe 6) |
| `ANNO_PROTOKOLL=0` | kein [Protokoll](formate/protokoll.de.md) schreiben |
| `ANNO_TRACE=<chr:pos,rsID>` | Stellen verfolgen wie `--trace` |
| `ANNO_SELTEN=0` | seltenen Teil zweigeteilter Pakete nicht öffnen (nur zum Messen, ändert das Ergebnis) |

## Ergebnis (ändern die Ausgabe)

| Variable | Wirkung bei `=0` |
|---|---|
| `ANNO_HAPLOTYP` | keine HCSQ |
| `ANNO_HCSQ_INDEL` | HCSQ nur aus SNVs, ohne Indels und MNVs |
| `ANNO_MIRNA` | kein `mature_miRNA_variant` (wie vorher: `non_coding_transcript_exon_variant`) |
| `ANNO_MT` | Mitochondrien wie in VEP: HGVSp teils mit der Codontabelle des Zellkerns, ATT>ATC am Start als `start_lost` |
| `ANNO_HGVSP_PROTEIN` | HGVSp von Indels und MNVs aus den betroffenen Codons wie in VEP, nicht aus dem Vergleich beider Proteine |
| `ANNO_FOLGE` | Folge von Indels und MNVs an Start und Stopp wie in VEP, nicht nach der Wirkung auf das Protein |
| `ANNO_HGVSC_ENDE` | HGVSc am Transkriptende wie in VEP: fehlt, wenn die 3'-Verschiebung darüber hinausgeht, abgeschnitten, wenn die Variante es tut |
| `ANNO_HGVSC_STOPP` | Intronbasen nach einem Stoppcodon am Exonende heißen wie in VEP `c.*1`, nicht `c.N+1` |
| `ANNO_HGVSC_PHASE` | in Transkripten, deren CDS mitten im Codon beginnt, zählen in HGVSc nur SNVs die fehlenden Basen mit, Indels und Introns nicht, wie in VEP |
| `ANNO_SPLEISS` | Spleiß- und UTR-Folgen von Delins, MNVs und an CDS-Grenzen ohne UTR wie in VEP |
| `ANNO_ALLEL_LINKS` | Allele werden zuerst von links gekürzt, wie `--minimal` in VEP, und nicht nach links geschoben |
| `ANNO_SPLEISS_LAGE` | die Folge eines Indels in einer Wiederholung richtet sich nach seiner Lage in der VCF, wie in VEP, ohne den Hinweis `splice_shifted` |
| `ANNO_STOPP_GLEICH` | Folge von Einfügungen am Stoppcodon wie in VEP, je nach Strang verschieden |
| `ANNO_HGVS_WEIT` | die 3'-Verschiebung für HGVSc und HGVSg endet wie in VEP nach 1000 Basen; längere Verdopplungen heißen dann Einfügung |
| `ANNO_FOLGE_RAND` | `start_lost` und `stop_lost` wie in VEP, wenn die Variante über das Exon oder das Transkript hinausreicht, `inframe_…` bei verschobenem Leseraster am Stoppcodon oder in einem unvollständigen letzten Codon, `stop_lost` und `stop_retained_variant` auch in Transkripten ohne Stoppcodon |
| `ANNO_STOPP_ERGAENZEN` | fehlt im GTF die Zeile `stop_codon`, endet das CDS vor dem Stoppcodon, wie im GTF |
| `ANNO_SV` | symbolische Allele (`<DEL>`, `<DUP>` und so weiter) und Bruchpunkte bekommen keine CSQ |
| `ANNO_EXON_WEG` | eine Deletion, die ein ganzes Exon mitnimmt, aber die beiden Basen Intron daneben stehen lässt, behält nur die Folge im Exon, wie in VEP |
| `ANNO_EXON_DOPPELT` | eine ausgeschriebene Einfügung, die ein ganzes Exon verdoppelt, bekommt die Folge ihrer Stelle (meist `intron_variant`), wie in VEP |
| `ANNO_UNSICHER` | der Bericht wertet die Kennzeichnung `UNSURE` des Variantencallers nicht aus |
| `ANNO_REF_PRUEFEN` | REF wird nicht mit der Referenz verglichen; Zeilen mit falscher REF bekommen eine CSQ wie in VEP |
| `ANNO_HCSQ_RASTER` | HCSQ verbindet Rasterverschiebungen nur im selben Codon, nicht solche, die das Leseraster weiter hinten wieder herstellen |
| `ANNO_HGVSG_REPEAT` | HGVSg ohne Wiederholungsschreibweise |
| `ANNO_SEQEDITS` | Referenzpeptid ohne SeqEdits (Selenocystein, initial_met) |
| `ANNO_CSQ_ERSETZEN` | vorhandenes INFO/CSQ bleibt stehen |
| `ANNO_BUILD_PRUEFEN` | Build der VCF und FASTA nicht prüfen (dann gilt GRCh38) |
| `ANNO_LANG=de` | Sprache der Meldungen auf der Konsole und erste Sprache der [Ergebnisseite](formate/bericht.de.md) (`de` oder `en`; sonst nach `LANG`, Vorgabe Englisch). Das [Protokoll](formate/protokoll.de.md) ist immer englisch, nur die Meldung eines Fehlers steht dort in der gewählten Sprache |
| `ANNO_PAKET_QUELLE=<url>` | andere Quelle für [`paket laden`](befehle/paketladen.de.md) |
| `ANNO_CLINVAR_DIREKT=0` | `paket clinvar` packt auf einem Thread und dann noch einmal um (dieselbe Datei, langsamer) |
| `ANNO_LADEN_RUST=0` | Datenpaket mit curl oder wget laden statt mit dem eingebauten HTTPS-Weg |
| `ANNO_LADEN_PAUSE_MS=<n>` | Pause vor dem zweiten Ladeversuch in Millisekunden (Vorgabe 1000, danach je doppelt) |
| `ANNO_LIFT_WIEDERHOLUNG` | GRCh37: Wiederholungsbereich von Indels bei der Übertragung nach GRCh38 nicht prüfen ([GRCh37](verfahren/grch37.de.md)) |
| `ANNO_GCIO` | Ein- und Ausgabe nur als VCF-Text/gzip |

## Tempo (Ausgabe gleich)

| Variable | Alter Weg bei `=0` |
|---|---|
| `ANNO_PIPELINE` | Blöcke nacheinander statt Pipeline |
| `ANNO_VORLADEN` | Paketblöcke nacheinander entpacken |
| `ANNO_ZUTEILER` | kein Vorrat im Speicherzuteiler |
| `ANNO_SPRINGEN` | nicht gesuchte Spalten einzeln lesen |
| `ANNO_RANS_SCHNELL` | rANS Ordnung 0 mit Prüfung je Wort |
| `ANNO_BREIT_EINMAL` | breite Tabellenblöcke in jedem Thread entpacken |
| `ANNO_CSQ_DIREKT` | CSQ-Felder über Zwischenliste |
| `ANNO_CDNA_ZAHL` | Exons je Aufruf sortieren, cDNA-Position über Text |
| `ANNO_ORD_MERKEN` | Exon-Reihenfolge je Aufruf prüfen, alle Exons durchlaufen |
| `ANNO_HGVSC_DIREKT` | HGVSc über `format!` |
| `ANNO_NUM_DIREKT` | EXON/INTRON, Positionen und Zahlen über `format!` |
| `ANNO_ZEILE_DIREKT` | Ausgabezeile und Transkriptname über `format!` |
| `ANNO_FMT6` | AF-Text über zwei Formatierungen |
| `ANNO_FMT6_GANZ` | AF-Ziffern über `format!` statt ganzzahlig |
| `ANNO_GTF_PARALLEL` | GTF auf einem Thread lesen |

## Pakete bauen

| Variable | Wirkung |
|---|---|
| `ANNO_FORMAT2=0` | Format 1 schreiben |
| `ANNO_TAB_SNV=0` | Tabellen ohne SNV-Code-Byte |
| `ANNO_SPIELRAUM=<x>` | Codec-Wahl: schnellster innerhalb x mal kleinster (Vorgabe 1,6; 1.1 = alter Stand) |
| `ANNO_WB_KLEIN=0` | LZMA-Wörterbuch immer 4 MiB |
| `ANNO_GTF_KURZ=0` | `transkripte` behält alle Attribute |
| `ANNO_GTF_BGZF=0` | `transkripte` schreibt gzip am Stück |
