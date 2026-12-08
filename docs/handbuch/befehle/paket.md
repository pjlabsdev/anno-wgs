# anno-wgs-paket

Baut und prüft die Datenpakete. Die Quelldaten (gnomAD, ClinVar, dbSNP, GENCODE) lädt der Nutzer selbst; Pakete werden nicht mitverteilt.

| Befehl | Zweck |
|---|---|
| `gnomad <joint.vcf.bgz\|-> <aus.tsv>` | gnomAD joint v4.1 auf die benötigten Felder kürzen (nur AC > 0) |
| `packen <aus.agp> <chrN.tsv[.gz]>...` | [gnomAD-Paket](../formate/agp.md) bauen |
| `pruefen <paket.agp> <chrN.tsv[.gz]>...` | jede Variante zurücklesen und vergleichen |
| `zusammenfuegen <aus.agp> <teil.agp>...` | Teilpakete (je Chromosom) zusammenfügen |
| `umpacken <ein> <aus> [threads]` | Paket oder Tabelle in Format 2 umschreiben, jeder Block geprüft |
| `zweiteilen <ein.agp> <aus.agp> [schwelle] [threads]` | [Zweiteilung](../verfahren/zweiteilung.md) des gnomAD-Pakets (Vorgabe AF ≥ 1e-4) |
| `zweiteilen <ein.awt> <aus.awt> <gnomad-häufig.agp> [threads]` | Tabelle nach demselben Schlüssel zweiteilen |
| `clinvar <clinvar.vcf.gz> <aus.awt>` | ClinVar-[Tabelle](../formate/awt.md) bauen |
| `clinvar-pruefen <clinvar.awt> <clinvar.vcf.gz>` | ClinVar-Tabelle zurücklesen und vergleichen |
| `dbsnp <dbsnp.vcf.bgz\|-> <aus.awt>` | rsID-Tabelle aus dbSNP bauen |
| `dbsnp-pruefen <rsid.awt> <dbsnp.vcf.bgz>` | rsID-Tabelle zurücklesen und vergleichen |
| `transkripte <gencode.gtf.gz> <aus.gtf.gz>` | GTF auf die benötigten Zeilen kürzen (BGZF) |

Jeder Befehl schreibt erst unter vorläufigem Namen (`.tmp`) und benennt nach der Prüfung um.
