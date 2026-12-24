# Changelog

## Unreleased

No version has been released yet. This is what the first one contains, by topic. The full
development history with every single measurement is in German:
[docs/entwicklung.de.md](docs/entwicklung.de.md). Every switch and its effect:
[docs/handbuch/schalter.md](docs/handbuch/schalter.md).

### Consequences and HGVS

- `anno-wgs annotate`: VCF, VCF.gz or BCF in, the same with `INFO/CSQ` in VEP format out
  (27 fields, the first 22 like VEP `--fields`), on all threads. Rules of Ensembl VEP 116
  (default) and VEP 105.
- Against VEP 105 (gnomAD 4.1 exomes, GENCODE 39): chr21 (development, 17,865,009 pairs of
  variant and transcript) and chr22 (check, 42,428,905 pairs) 100 % equal in all fields except
  Consequence, 99.9984 % and 99.9968 %. Unseen, measured once: chr13 (24,200,188 pairs) and
  chr17 (115,179,000 pairs), again all fields 100 % except Consequence (657 and 3,877). Nearly
  all differences are mature miRNAs, whose coordinates are missing in the GENCODE GTF.
- Against VEP 116.3 (GTF mode, chr21, 17,867,266 pairs): all fields except FLAGS at least
  99.985 % equal.
- HGVSg against ClinVar 2025-05-04, chr21: 17 differences in 40,887 (99.958 % equal), VEP
  116.3 with `--hgvsg` 396 (99.031 %). The 17 describe the same variant in another notation.
- HGVSc and HGVSp with the 3' shift of VEP; selenocysteine and non-ATG starts as in the VEP
  cache.
- An existing `INFO/CSQ` is replaced, not written twice.

### Variants that act together (HCSQ)

- `INFO/HCSQ` gives the joint consequence of variants in the same codon on the same haplotype;
  `CSQ` stays as in VEP. SNVs: GIAB HG002 52 of 52 correct (VEP 116.3: 0), HGDP+1KG chr21
  15,998 of 15,998 (VEP: 0), chr22 5,128 of 5,128 (VEP: 1).
- With indels and MNVs: HGDP+1KG chr19 (unseen) 138 of 138, simulated 9,453 of 9,453.
- Frameshifts in different codons that cancel each other (up to 100 bases apart, same exon)
  are joined too, with everything between them: HGDP+1KG chr16 (unseen) 8,172 of 8,172, of
  which 8,045 are joined only through the reading frame; simulated 52,004 of 52,004.

### Data pack

- One folder with gnomAD joint v4.1 (736,080,165 variants), ClinVar and the GENCODE v49
  transcripts: 5.73 GB. Optional rsIDs from dbSNP 156 (1,287,648,045 alleles). Every entry was
  read back, 0 differences.
- `anno-wgs pack load|check|list|clinvar` with a built-in manifest (size, SHA-256, release,
  license), parts of 500 MB, resuming after an interruption.
- Loading is pure Rust (ureq, rustls, graviola), without curl and without a C library. ClinVar
  (202.5 MB) byte-identical to curl, 2.6 s against 2.5 to 3.0 s. `ANNO_LADEN_RUST=0` uses curl
  or wget.
- `pack clinvar` packs in one pass on all threads: 4,627,042 lines in 3:02 min with 4 threads
  instead of about 14 min (the old way was measured with a second run beside it), 2.5 instead
  of 4.0 GB of memory, byte-identical. `ANNO_CLINVAR_DIREKT=0` takes the old way.
- `annotate` adds 15 `gnomAD_*` and 9 `ClinVar_*` fields per ALT, and `dbSNP`.

### GRCh37

- The build is recognised by the lengths of the main chromosomes. CSQ, HGVSc and HGVSp run on
  GRCh37 with GENCODE v19; gnomAD, ClinVar and rsIDs come from the GRCh38 pack through a chain
  file. Transfer against ClinVar: 422,272 of 422,354 equal, 53 different, 29 not transferred.
- HG002 on both builds: 4,038,374 shared alleles with equal gnomAD, ClinVar and rsID values, 0
  different.

### Report, log and interfaces

- `annotate --report` or `anno-wgs report`: `PREFIX.report.json` (`genome.report.v1`),
  `PREFIX.html` in English and German, `PREFIX.variants.tsv`. ClinVar findings against a join of
  its own: 306,115 of 306,115 found, 0 extra.
- `rare_high` follows the joint consequence (HCSQ) where there is one on every copy.
  HG002: 15 instead of 16 rare high-impact variants.
- Fixed: the report compared the sample number in HCSQ with the sample name and therefore never
  showed joint consequences.
- Run log `genome.log.v1`, `--trace`, `anno-wgs diag`, fixed error codes `NW-E…`, MCP server
  `anno-wgs mcp`. No genotypes in log or MCP answers.
- Messages, handbook, README and `docs/ablauf.html` in English, German as second language
  (`ANNO_LANG=de`, `*.de.md`, `docs/ablauf.de.html`). Tests keep both in step.

### Speed

- HG002, whole genome (4,048,342 lines) with the data pack and rsIDs, 4 threads in the cloud:
  11:24 min at first, 0:58 min now, byte-identical output at every step. The steps: own pack
  format with rANS coding, frequent and rare variants in separate files, a pipeline over whole
  blocks, an allocator with a stock per thread, CSQ text written without intermediate strings.
- HCSQ with joined frameshifts: 58.3 s against 54.8 s without (one run each).

### Packages

- Publishing a version (tag `v…`) builds ZIP packages for macOS (arm64 and x86_64 in one), Linux
  and Windows. Releases that only hold data are left alone.

### Validation

- `anno-wgs-validate` checks against gnomAD/VEP, ClinVar, haplotypes, both builds and
  simulations. Results and commands are in `validation/results`.
