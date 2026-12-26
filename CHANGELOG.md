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
  chr17 (115,179,000 pairs), again all fields 100 % except Consequence (657 and 3,877). These
  differences are mature miRNAs, whose positions are missing in the GENCODE GTF.
- `mature_miRNA_variant` from a built-in table of the mature miRNAs in NCBI RefSeq (GRCh38 and
  GRCh37). Differences to VEP 105 on chr21 285 to 2, chr22 1,339 to 18, chr13 657 to 0, chr17
  3,877 to 52; chrX (34,092,528 pairs, measured for the first time) 50, chrY (512,671) 0.
  `ANNO_MIRNA=0` turns it off.
- Where VEP is wrong, the rules 116 now deviate, checked without VEP by putting simulated
  variants into the transcript and translating it (`anno-wgs-validate protein`): of 35,369,172
  protein names on all chromosomes 0 are wrong, by the rules of VEP 4,764,841. Most of these variants were
  placed on purpose at start and stop codons, so this is not the error rate on real variants.
  - HGVSp of indels and MNVs comes from comparing both proteins (`ANNO_HGVSP_PROTEIN=0`: as VEP).
  - Mitochondria use codon table 2 throughout, and ATA, ATC, ATG and ATT are start codons
    (`ANNO_MT=0`); a change between them is `start_retained_variant`. VEP translates frameshifts there with the nuclear table: 2,777 of 10,167 names
    on chrM wrong.
  - `start_lost`, `stop_lost`, `stop_gained` and `stop_retained_variant` of indels and MNVs follow
    the protein (`ANNO_FOLGE=0`): 3,337 wrong consequences at start and stop, now 0.
  - HGVSc at the transcript ends (`ANNO_HGVSC_ENDE=0`: as VEP). VEP gives no HGVSc if the 3'
    shift would leave the transcript; now the shift stops at the last base. VEP 116 also cuts
    off variants that reach beyond the transcript, so that a deletion of 17 bases is named as a
    deletion of 1; they now get an HGVSc only if an equivalent position lies fully inside. Around
    the ends of all coding transcripts 0 of 50,046,257 HGVSc are wrong or missing, 12,737,750 by
    VEP rules; of the consequences and protein names there 0 of 2,894,797 are wrong, 191,744 by
    VEP rules.
  - If the stop codon ends exactly at the exon end, intron bases behind it are `c.1170+431`, not
    `c.*431`, a position in the 3' UTR (`ANNO_HGVSC_STOPP=0`: as VEP).
  - Consequences of indels in repeats no longer depend on which end of the repeat the VCF names
    (`ANNO_SPLEISS_LAGE=0`: as VEP). They follow the most 3' position, as HGVSc does, and a splice
    site counts as lost only if no equivalent position leaves it intact and strong. It counts as
    weakened if the polypyrimidine tract is cut, a second `AG` comes before the exon, the base
    before the `AG` becomes a purine, the whole exon is missing, or an exon is duplicated with its
    donor. Of 251,650 ClinVar indels (2025-05), 233 benign and 29 pathogenic lose IMPACT HIGH, 311
    pathogenic and 52 benign gain it. In HG002 52 variants lose it and 52 gain it, among them
    HSD17B13 rs72613567, now `splice_donor_variant`.
  - FLAGS has the new value `splice_shifted` if an indel touches a splice site only in an
    equivalent position. The report lists rare ones without another effect on a protein as
    `rare_splice_shifted` and counts them in the key findings. All 43 pathogenic ClinVar indels
    that lose IMPACT HIGH stay visible in the report.
  - Splice consequences of delins and MNVs follow the bases really changed (`ANNO_SPLEISS=0`:
    as VEP): 28,482 of 16,346,812 wrong, now 0.
  - In transcripts whose CDS starts inside a codon all HGVSc positions count the missing bases,
    not only those of SNVs (`ANNO_HGVSC_PHASE=0`: as VEP): of 24,977,825 names in exons and introns
    122,654 wrong or missing, now 0.
  - Each allele of a line with several is trimmed and left-aligned, so that it gets the same
    result as in a line of its own (`ANNO_ALLEL_LINKS=0`: as VEP `--minimal`).
  - An insertion at the stop codon that leaves the protein unchanged is `stop_retained_variant`
    alone, on both strands (`ANNO_STOPP_GLEICH=0`: as VEP).
  - A deletion that takes the stop codon and reaches into the intron or beyond the transcript is
    `stop_lost`, with the start codon `start_lost` (`ANNO_FOLGE_RAND=0`: as VEP, which says
    `stop_retained_variant` or `coding_sequence_variant`). Around the exon borders at the start and
    stop codon of all coding transcripts 30,228,120 of 59,506,193 consequences were wrong, now 0. Of the
    ClinVar indels 6 pathogenic and 4 unclear ones gain IMPACT HIGH, none loses it. A shifted
    reading frame right at the stop codon is no longer called `inframe_deletion`.
  - A transcript whose CDS ends without a stop codon no longer gets `stop_lost` or
    `stop_retained_variant` there; a stop in the middle of the CDS of the reference can still be lost.
    Of 15,950,876 consequences in such transcripts 15,768 were wrong, now 0 (`ANNO_FOLGE_RAND=0`).
  - An indel that shifts the reading frame is never `inframe_insertion`, also in an incomplete last
    codon, and an immediate stop is `stop_gained` with `frameshift_variant`, not with
    `protein_altering_variant`: of 38,887,403 consequences 1,125,314 were wrong, now 0
    (`ANNO_FOLGE_RAND=0`).
  - GENCODE leaves out the `stop_codon` line for 12 transcripts of version 49, among them KCNIP2,
    BMPR1B and TRPM1. A stop codon right after the CDS now belongs to it, as in the Ensembl cache
    and gnomAD; a lost stop there was a `3_prime_UTR_variant` (`ANNO_STOPP_ERGAENZEN=0`: as the GTF).
  - Duplications of more than 1,000 bases are named `dup`. VEP looks only 1,000 bases ahead for the
    3' shift and calls them insertions (`ANNO_HGVS_WEIT=0`: as VEP).
    Long deletions at the tiny exon gaps of some transcripts (EEF1A2, PANX2) give the same result on
    both strands.
  - All ClinVar names on the MANE transcripts (`anno-wgs-validate clinvar-lesen`, December 2026):
    each name that differs is put into the sequence to decide which one describes the variant. Of
    4,691,282 HGVSc names of anno-wgs 0 are wrong; 1,356 ClinVar names describe another change than the
    ClinVar VCF ([results](validation/results/clinvar_namen/README.md)).
  - Two new checks without VEP over all chromosomes: `anno-wgs-validate hgvs` reads every name,
    position and splice consequence back on the genome, `spiegel` turns everything to the opposite
    strand ([results](validation/results/lage_unabhaengig/README.md)). With all switches at 0 the
    output is byte-identical to before; HG002 takes the same time as before.
  - HG002, whole genome, before the last five points: 2,255 of 4,048,342 lines change. 549 HGVSc are new, 108 cut-off ones are
    removed and 2,656 corrected. The number after `extTer` is now the position of the new stop,
    as HGVS defines it.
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
- Findings that the variant caller flags as unsure (`INFO/UNSURE` of call-wgs) are marked in the
  tables, sorted behind the certain ones, counted in the key findings and never called certain.
  `variants.tsv` then has the columns `caller_unsure` and `caller_doubt`. `ANNO_UNSICHER=0`
  turns it off; without the flag in the VCF header the list is unchanged.
- Fixed: the report compared the sample number in HCSQ with the sample name and therefore never
  showed joint consequences.
- Run log `genome.log.v1`, `--trace`, `anno-wgs diag`, fixed error codes `NW-E…`, MCP server
  `anno-wgs mcp`. No genotypes in log or MCP answers.
- Messages, handbook, README and `docs/ablauf.html` in English, German as second language
  (`ANNO_LANG=de`, `*.de.md`, `docs/ablauf.de.html`). Tests keep both in step.

### Unusual and damaged input

- A line whose REF does not match the reference gets no CSQ, and the run ends with a warning. A
  variant from another build got a consequence before that looked right. `ANNO_REF_PRUEFEN=0`
  annotates it as VEP does.
- Structural variants: symbolic alleles (`<DEL>`, `<DUP>`, `<INS>`, `<INV>`, `<CNV>`) and breakends
  get gene and consequence (`ANNO_SV=0`: no CSQ, as before). An exact deletion gets the same result as its
  written-out form, a duplication is judged by the mRNA the cell reads from it, and an inversion or
  breakend that cuts a transcript is HIGH (VEP: MODIFIER). Imprecise ends get the flag `imprecise`
  and no HGVS name. Checked without VEP on all chromosomes (`anno-wgs-validate sv`): 0 of 960,213
  statements wrong. In the structural variants and copy numbers of HG002 (35,642 lines) 2 alleles are left
  without CSQ, before 3,086. Symbolic alleles do not enter the report yet.
- A deletion of a whole exon that leaves the two intron bases next to it names the lost splice sites
  (`ANNO_EXON_WEG=0`: as VEP), and a written-out insertion that duplicates a whole exon gets the
  consequence of the duplication (`ANNO_EXON_DOPPELT=0`: as VEP). Of 6,677 pathogenic long indels in
  ClinVar with IMPACT HIGH, 5 are new and 4 are now `inframe_insertion`; benign ones do not change.
  The SNVs and indels of HG002 stay byte-identical.
- Lines that are not readable (fewer than 8 columns, no number in POS) and lines on chromosomes
  missing in the reference are counted and reported. ALT equal to REF gets no CSQ.
- Ordinary gzip is read, not only BGZF. A BGZF file without its end marker gives a warning, it is
  probably truncated.
- The output is written as `<output>.part` and renamed when complete, so a stopped run leaves no
  half file that looks like a result. If `-i` and `-o` are the same file, the run stops with
  NW-E022.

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
