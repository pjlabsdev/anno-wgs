# anno-wgs

[Deutsch](README.de.md)

Variant annotation: consequences on transcripts, dbSNP, ClinVar and gnomAD frequencies, on your computer and without a network.

Part of PJ Labs: every external tool of the genome analysis is replaced by an own tool, written entirely in Rust, faster and more accurate than the original, measured on a truth that does not depend on the original.

**Replaces:** Ensembl VEP, bcftools annotate, SnpEff

## Status

In development, no release yet. Measured (details in [`validation/results`](validation/results) and in the [manual](docs/handbuch/index.md)):

- **Speed:** whole HG002, 4,048,342 lines with gnomAD, ClinVar and rsIDs, in about 1 minute on 4 cores.
- **Protein names (HGVSp)**, checked by translating the changed sequence, without VEP: 0 of 35,369,172 wrong on all chromosomes (simulated variants, most of them placed on purpose at start and stop codons, where VEP errs most); by the rules of VEP 4,764,841 ([where anno-wgs deviates from VEP](docs/handbuch/verfahren/csq.md)).
- **Variants that act together** ([HCSQ](docs/handbuch/verfahren/hcsq.md)), in the same codon or as frameshifts that cancel each other: 8,172 of 8,172 cases with indels or MNVs correct (HGDP+1KG, chr16, unseen); each variant alone by the rules of VEP: 0.
- **GRCh37:** HG002 on both builds, 4,038,374 alleles with equal gnomAD, ClinVar and rsID values, none different.

## Usage

```sh
anno-wgs pack load annodata            # once, 5.7 GB; rsIDs with --rsid, GRCh37 with --grch37
anno-wgs annotate --pack annodata --fasta GRCh38.fa -i in.vcf.gz -o out.vcf.gz --report
```

Messages are in English, with `ANNO_LANG=de` in German. `--report` also writes a [report part, a result page and a list of findings](docs/handbuch/formate/bericht.md): pathogenic variants from ClinVar, genes of the list ACMG SF v3.3 and rare variants with high impact. The [data pack](docs/handbuch/befehle/paketladen.md) is loaded with checksums, and an interrupted download resumes.

GRCh38 and GRCh37 (b37, hs37d5, hg19) are recognised by the chromosome lengths. On GRCh37 consequences and HGVS use GENCODE v19; gnomAD, ClinVar and rsIDs come from the same GRCh38 packs through the chain GRCh37→GRCh38 (`--chain` or in the pack folder), see [GRCh37](docs/handbuch/verfahren/grch37.md).

To build the gnomAD pack yourself (exact, gnomAD joint v4.1, format in `src/paket.rs`):

```sh
anno-wgs-paket gnomad gnomad.joint.v4.1.sites.chr21.vcf.bgz chr21.tsv
anno-wgs-paket packen gnomad.agp chr1.tsv.gz … chrY.tsv.gz
anno-wgs-paket pruefen gnomad.agp chr1.tsv.gz … chrY.tsv.gz
```

## How it works

The program as a diagram: [English](docs/ablauf.html), [Deutsch](docs/ablauf.de.html).

## Manual

All commands, switches (`ANNO_*`), file formats and methods: [docs/handbuch/index.md](docs/handbuch/index.md). A test (`tests/handbuch.rs`) checks that every command and every environment variable is in it, that all links resolve and that the English and German pages match.

## License

MIT. Research use only.
