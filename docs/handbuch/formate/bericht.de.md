# Berichtsteil und Ergebnisseite

`anno-wgs annotate … --report` oder später `anno-wgs report aus.vcf.gz` schreibt neben die annotierte VCF:

| Datei | Inhalt |
|---|---|
| `PREFIX.report.json` | Berichtsteil für den Gesamtbericht von Genome, Schema `genome.report.v1`, Aufbau wie bei apoe-wgs |
| `PREFIX.html` | Ergebnisseite in einer Datei ohne Netz: Deutsch und Englisch, Reiter „Ergebnis“ und „Details“ (beides ohne JavaScript), hell und dunkel, Druck auf A4 mit Seitenzahlen |
| `PREFIX.variants.tsv` | volle Liste der Funde mit allen Werten, Spaltennamen englisch |

Der Bericht liest nur die fertige VCF und den Kopf von `PREFIX.log.jsonl`; er rechnet keine Annotation neu. HG002 ganz (4,05 Mio Zeilen): 12 s mit 4 Threads. Alles bleibt auf dem Rechner. Anders als das Protokoll enthalten die drei Dateien Genotypen.

## Was in die Liste kommt

- `clinvar_plp`: ClinVar nennt das Allel pathogen oder wahrscheinlich pathogen, auch mit geringer Penetranz; „widersprüchlich“ zählt nicht. Die Sterne folgen der Prüfstufe von ClinVar (0 bis 4).
- `rare_high`: selten und hohe Wirkung nach VEP auf einem maßgeblichen proteinkodierenden Transkript. Selten heißt unter 1 % in gnomAD insgesamt und in den Gruppen afr, amr, eas, nfe und sas; nicht in gnomAD zählt als selten. Hat die Probe auf jeder Kopie eine gemeinsame Folge mit anderen Varianten ([HCSQ](../verfahren/hcsq.de.md)), zählt deren Wirkung: zwei Rasterverschiebungen, die einander aufheben, sind keine hohe Wirkung, zwei Missense-Varianten, die zusammen einen Stopp ergeben, schon.
- `rare_moderate`: selten und mäßige Wirkung (z. B. Missense, oder nur einzeln betrachtet hoch). Nur in der TSV.
- `rare_splice_shifted`: selten, ohne eine dieser Wirkungen, aber ein Indel in einer Wiederholung, das in gleichwertiger Lage eine Spleißstelle trifft ([FLAGS](../verfahren/csq.de.md) `splice_shifted`). Die Zeilen stehen nur in der TSV, ihre Zahl in den Kernaussagen.

Gezählt werden nur Allele, die die Probe trägt (`--sample`, Vorgabe: die erste). Ohne Probe zählen alle Allele, ohne Genotyp.

## Transkript

Maßgeblich ist MANE Select, MANE Plus Clinical oder das kanonische Transkript; hat ein Gen keines davon (GENCODE v19 auf GRCh37), jedes proteinkodierende. Trifft eine Variante mehrere Gene, gilt: kodierend, UTR oder Spleißstelle vor Exon eines benannten RNA-Gens, vor Intron, vor Nachbarschaft (das nächste Gen); unbenannte lncRNA zuletzt.

## ACMG-SF-Gene

Liste ACMG SF v3.3 (84 Gene, doi:10.1016/j.gim.2025.101454). `acmg_sf` in der TSV:

| Wert | Bedeutung |
|---|---|
| `yes` | Regel erfüllt: eine Kopie; bei rezessiven Genen homozygot oder hemizygot |
| `two_variants_phase_unknown` | zwei verschiedene Varianten im selben rezessiven Gen, Phase offen |
| `carrier` | eine Kopie in einem rezessiven Gen |
| `.` | nicht auf der Liste oder nicht erfasst |

Besondere Regeln: HFE nur p.Cys282Tyr homozygot; TTN nur verkürzend; APOB und PCSK9 nur nicht verkürzend (gelistet ist die familiäre Hypercholesterinämie); ABCD1 hemizygot, homozygot oder zwei Varianten. Ob die Krankheit in ClinVar zur Liste passt, prüft der Bericht nicht.

## Gut belegt

`well_supported = yes`: FILTER ist PASS oder leer, Tiefe ab 10, GQ ab 20 und Anteil der Variante an den Reads ab 20 %. Fehlt DP oder GQ in der VCF, gilt der Genotyp nicht als belegt. Schwach belegte Funde bleiben in der Liste und tragen ein `?`.

## Unsicher laut Caller

call-wgs kennzeichnet Aufrufe, deren Variante oder Genotyp nicht sicher ist, mit `INFO/UNSURE` und nennt den Grund in `INFO/DOUBT`. Der Bericht zeigt solche Funde in jeder Tabelle mit „(unsicher)“, ordnet sie hinter die sicheren und zählt sie in den Kernaussagen. Ein einzelner ACMG-SF-Fund bekommt auch den Grund, und seine Sicherheit ist `none`. `variants.tsv` hat dann am Ende zwei Spalten mehr: `caller_unsure` (`yes`, `no`) und `caller_doubt` (Gründe wie in der VCF, `.` wenn nur die Wahrscheinlichkeit zu niedrig ist). Bei einer VCF, deren Kopf `UNSURE` nicht nennt, bleibt `variants.tsv` unverändert. `ANNO_UNSICHER=0` übergeht die Kennzeichnung.

## Geprüft

`anno-wgs-validate bericht` verknüpft die Eingabe-VCF selbst mit der ClinVar-VCF. Alle 306.115 pathogenen oder wahrscheinlich pathogenen Einträge aus ClinVar 2025-05-04 als künstliche Probe: 306.115 gefunden, 0 überzählig, Sterne alle gleich, Gen in 305.998 von 306.080 Fällen wie in ClinVar. HG002: 4 von 4.
