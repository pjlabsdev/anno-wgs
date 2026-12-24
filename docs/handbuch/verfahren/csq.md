# Consequences and HGVS (CSQ)

Follows the rules of Ensembl VEP 116 (default) and 105 (`--rules 105`): all SO terms for short variants, EXON/INTRON, cDNA, CDS and protein position, amino acids, codons, DISTANCE, HGVSc and HGVSp with the 3' shift as VEP, HGVSg by the HGVS recommendation.

Truth: gnomAD 4.1 exomes (VEP 105) for the core CSQ, ClinVar HGVSg and ClinVar names for HGVS. Measured with [anno-wgs-validate](../befehle/validate.md).

## Where the result differs from VEP 116

These points deviate on purpose, because VEP is wrong there. Each has a [switch](../schalter.md) that restores the output of VEP; `--rules 105` always reproduces VEP 105 except for the first and the last point.

- **Mitochondria** (`ANNO_MT`): VEP translates frameshifts, extensions and duplications on chrM with the codon table of the nucleus, which gives a wrong amino acid or stop in many names. ATA, ATC, ATG and ATT all count as start codons.
- **HGVSp of indels and MNVs** (`ANNO_HGVSP_PROTEIN`): the name comes from comparing the reference protein with the translated changed sequence, as HGVS defines it. VEP builds it from the affected codons and gives malformed or wrong names at start and stop and after some 3' shifts. An immediate stop is written as substitution (`p.Cys335Ter`), a changed start codon as `p.Met1?`, and the number in `extTer` is the position of the new stop (VEP: one less).
- **Consequence at start and stop** (`ANNO_FOLGE`): `start_lost`, `stop_lost`, `stop_gained` and `stop_retained_variant` of indels and MNVs follow what happens to the protein.
- **HGVSc at the transcript end** (`ANNO_HGVSC_ENDE`): the 3' shift stops at the last base. VEP gives no HGVSc if the shift would go further, and for some insertions it names a base outside the transcript. A variant that reaches beyond the transcript is cut off by VEP 116, so the name describes a smaller change; here it gets an HGVSc only if an equivalent position lies fully inside.
- **Stop at the exon border** (`ANNO_HGVSC_STOPP`): if the stop codon ends exactly at the exon end, the intron base behind it is `c.1170+431`. VEP names it `c.*431`, a position in the 3' UTR.
- **Indels in repeats** (`ANNO_SPLEISS_LAGE`): in a repeat many positions describe the same change, and the VCF names the leftmost. VEP takes the consequence from there and the name from the rightmost, so both can contradict each other, and a gene on the other strand gives another result. Here the consequence follows the most 3' position, as the name. At a splice site, an equivalent position that leaves the first six and the last two bases of the intron intact wins: `CAG|GTGTGT` without its first `GT` is `CAG|GTGT` again, the site is not lost. If there is no such position, the splice site is changed. It also counts as changed if it is still there but weakened: the polypyrimidine tract loses at least four pyrimidines, a second `AG` comes before the exon, the base before the `AG` becomes a purine, the whole exon is missing, or at least 30 bases of the exon are duplicated with the donor. If an equivalent position touches a splice site and the consequence does not name it, FLAGS contains `splice_shifted`. An effect is then unlikely but not ruled out.
- **Splice consequences of delins and MNVs** (`ANNO_SPLEISS`): they follow the bases really changed. VEP takes the longer allele as length for unequal alleles and reports splice sites next to it, and for an MNV keeps `splice_region_variant` only from its last part. If the CDS ends exactly at an exon border, an intron follows, not a UTR.
- **Numbering with an incomplete start** (`ANNO_HGVSC_PHASE`): in a transcript whose CDS starts inside a codon the missing bases count in every HGVSc position. VEP counts them only for SNVs, so that an SNV and a deletion of the same base get different numbers.
- **Several alleles in one line** (`ANNO_ALLEL_LINKS`): each allele is trimmed and left-aligned, so that it gets the same result as in a line of its own.
- **Insertion at the stop codon** (`ANNO_STOPP_GLEICH`): if the protein stays the same, the consequence is `stop_retained_variant` alone. VEP decides by strand and also names an insertion that does not exist in the protein.
- **Wrong REF** (`ANNO_REF_PRUEFEN`): a line whose REF does not match the reference gets no CSQ, and the run ends with a warning. VEP annotates it.

`mature_miRNA_variant` uses the positions of the mature miRNAs from NCBI RefSeq (built in, `ANNO_MIRNA`), because the GENCODE GTF does not contain them.

These rules are checked without VEP: `anno-wgs-validate protein` puts simulated variants into the transcript, translates it and compares the result with name and consequence. On all chromosomes none of 9,257,762 protein names is wrong in transcripts with one stop at the end of the CDS; by the rules of VEP 22,046 are. In 53 genes, such as olfactory receptors, KIR2DS4 and CYP2D7, 2,709 names remain open: their CDS has a stop in the middle on GRCh38, and the names follow the CDS of the database as in VEP.

Two more checks cover introns, UTR and non-coding transcripts, again without VEP: `anno-wgs-validate hgvs` reads every name, position and splice consequence back on the genome, and `spiegel` turns everything to the opposite strand, where the result must stay the same. Of 24,877,115 names in exons and introns none is wrong, by the rules of VEP 113,167 (`validation/results/lage_unabhaengig`).
