# anno-wgs-paket

Baut und prüft die Datenpakete. Fertige Pakete lädt [`anno-wgs paket laden`](paketladen.de.md); diese Befehle braucht nur, wer sie selbst baut.

| Befehl | Zweck |
|---|---|
| `gnomad <joint.vcf.bgz\|-> <aus.tsv>` | gnomAD joint v4.1 auf die benötigten Felder kürzen (nur AC > 0) |
| `packen <aus.agp> <chrN.tsv[.gz]>...` | [gnomAD-Paket](../formate/agp.de.md) bauen |
| `pruefen <paket.agp> <chrN.tsv[.gz]>...` | jede Variante zurücklesen und vergleichen |
| `zusammenfuegen <aus.agp> <teil.agp>...` | Teilpakete (je Chromosom) zusammenfügen |
| `umpacken <ein> <aus> [threads]` | Paket oder Tabelle in Format 2 umschreiben, jeder Block geprüft |
| `zweiteilen <ein.agp> <aus.agp> [schwelle] [threads]` | [Zweiteilung](../verfahren/zweiteilung.de.md) des gnomAD-Pakets (Vorgabe AF ≥ 1e-4) |
| `zweiteilen <ein.awt> <aus.awt> <gnomad-häufig.agp> [threads]` | Tabelle nach demselben Schlüssel zweiteilen |
| `clinvar <clinvar.vcf.gz> <aus.awt>` | ClinVar-[Tabelle](../formate/awt.de.md) bauen |
| `clinvar-pruefen <clinvar.awt> <clinvar.vcf.gz>` | ClinVar-Tabelle zurücklesen und vergleichen |
| `dbsnp <dbsnp.vcf.bgz\|-> <aus.awt>` | rsID-Tabelle aus dbSNP bauen |
| `dbsnp-pruefen <rsid.awt> <dbsnp.vcf.bgz>` | rsID-Tabelle zurücklesen und vergleichen |
| `transkripte <gencode.gtf.gz> <aus.gtf.gz>` | GTF auf die benötigten Zeilen kürzen (BGZF) |
| `manifest <liste.tsv> <version> <quelle-url> [ordner]` | Manifest für `paket laden` ausgeben; mit `ordner` die Stücke zum Hochladen schreiben |

Jeder Befehl schreibt erst unter vorläufigem Namen (`.tmp`) und benennt nach der Prüfung um.
