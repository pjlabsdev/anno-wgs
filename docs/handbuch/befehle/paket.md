# anno-wgs-paket

Builds and checks the data packs. Finished packs are loaded by [`anno-wgs pack load`](paketladen.md); these commands are only for building your own.

| Command | Purpose |
|---|---|
| `gnomad <joint.vcf.bgz\|-> <out.tsv>` | shorten gnomAD joint v4.1 to the fields needed (only AC > 0) |
| `packen <out.agp> <chrN.tsv[.gz]>...` | build the [gnomAD pack](../formate/agp.md) |
| `pruefen <pack.agp> <chrN.tsv[.gz]>...` | read back and compare every variant |
| `zusammenfuegen <out.agp> <part.agp>...` | join partial packs (one per chromosome) |
| `umpacken <in> <out> [threads]` | rewrite a pack or table in format 2, every block checked |
| `zweiteilen <in.agp> <out.agp> [threshold] [threads]` | [split](../verfahren/zweiteilung.md) the gnomAD pack (default AF ≥ 1e-4) |
| `zweiteilen <in.awt> <out.awt> <gnomad-frequent.agp> [threads]` | split a table by the same key |
| `clinvar <clinvar.vcf.gz> <out.awt>` | build the ClinVar [table](../formate/awt.md) |
| `clinvar-pruefen <clinvar.awt> <clinvar.vcf.gz>` | read back and compare the ClinVar table |
| `dbsnp <dbsnp.vcf.bgz\|-> <out.awt>` | build the rsID table from dbSNP |
| `dbsnp-pruefen <rsid.awt> <dbsnp.vcf.bgz>` | read back and compare the rsID table |
| `transkripte <gencode.gtf.gz> <out.gtf.gz>` | shorten a GTF to the lines needed (BGZF) |
| `manifest <list.tsv> <version> <source-url> [folder]` | print the manifest for `pack load`; with `folder` write the parts for the upload |

Every command writes under a temporary name (`.tmp`) first and renames after the check.
