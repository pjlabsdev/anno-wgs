# anno-wgs manual

anno-wgs annotates variants from VCF/BCF locally, without a network: consequences on transcripts by the rules of Ensembl VEP (CSQ), HGVS, haplotype consequences (HCSQ), gnomAD frequencies, ClinVar and rsIDs from dbSNP. Research use only.

[Deutsche Fassung](index.de.md)

## Commands

- [annotate](befehle/annotate.md): annotate a VCF
- [pack](befehle/paketladen.md): load and check the data pack, renew ClinVar
- [mcp](befehle/mcp.md): MCP server for Claude and other agents
- [anno-wgs-paket](befehle/paket.md): build, check, repack and split data packs
- [anno-wgs-validate](befehle/validate.md): measure against VEP, ClinVar and haplotype truth

## Formats

- [Data pack folder](formate/paketordner.md)
- [gnomAD pack `.agp`](formate/agp.md)
- [Table `.awt` (ClinVar, rsIDs)](formate/awt.md)
- [Output VCF](formate/ausgabe.md)
- [Report part and result page](formate/bericht.md)
- [Run log `genome.log.v1`](formate/protokoll.md)

## Methods

- [Consequences and HGVS (CSQ)](verfahren/csq.md)
- [Haplotype consequences (HCSQ)](verfahren/hcsq.md)
- [Structural variants](verfahren/strukturvarianten.md)
- [Splitting frequent and rare variants](verfahren/zweiteilung.md)
- [Speed: pipeline and measurement](verfahren/tempo.md)
- [GRCh37: recognition and transfer to GRCh38](verfahren/grch37.md)

## Errors

- [Error codes `NW-E…`](fehler.md)

## Switches

- [Environment variables `ANNO_*`](schalter.md)
