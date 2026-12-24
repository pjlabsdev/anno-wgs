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
- **Wrong REF** (`ANNO_REF_PRUEFEN`): a line whose REF does not match the reference gets no CSQ, and the run ends with a warning. VEP annotates it.

`mature_miRNA_variant` uses the positions of the mature miRNAs from NCBI RefSeq (built in, `ANNO_MIRNA`), because the GENCODE GTF does not contain them.

These rules are checked without VEP: `anno-wgs-validate protein` puts simulated variants into the transcript, translates it and compares the result with name and consequence. On all chromosomes none of 9,257,762 protein names is wrong in transcripts with one stop at the end of the CDS; by the rules of VEP 22,046 are. In 53 genes, such as olfactory receptors, KIR2DS4 and CYP2D7, 2,805 names remain open: their CDS has a stop in the middle on GRCh38, and the names follow the CDS of the database as in VEP.
