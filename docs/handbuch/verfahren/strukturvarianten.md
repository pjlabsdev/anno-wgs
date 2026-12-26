# Structural variants

Symbolic alleles (`<DEL>`, `<DUP>`, `<INS>`, `<INV>`, `<CNV>`, `<CN0>`, `<CN2>` and higher) and breakends (`N[chr2:321681[`, `N.`) get a CSQ entry for every transcript up to 5000 bases away, like every other variant. `ANNO_SV=0` ([switch](../schalter.md)) leaves these lines without CSQ, and so does `--rules 105`.

The end comes from `INFO/END`, or from `INFO/SVLEN` if it is missing. Without either, and beyond the end of the chromosome, the allele gets no CSQ and counts as [skipped](../formate/protokoll.md).

## Consequences

The consequence says what happens to the transcript. `Allele` and `VARIANT_CLASS` hold the names of VEP (`deletion`, `duplication`, `tandem_duplication`, `insertion`, `mobile_element_insertion`, `inversion`, `copy_number_variation`, `chromosome_breakpoint`).

| Event | Consequence |
|---|---|
| whole transcript deleted or duplicated | `transcript_ablation`, `transcript_amplification` |
| whole transcript inverted | none beyond the type of transcript |
| deletion | the same as for the written-out deletion: splice sites, start, stop, reading frame, HGVSc, HGVSp |
| duplication inside the transcript | whole exons in the CDS: `inframe_insertion` or `frameshift_variant`, with `feature_elongation`; if an intact copy of the mRNA remains, only the location |
| duplication beyond one end of the transcript | only the location, since a whole copy remains next to it |
| insertion of unknown sequence | in the CDS `feature_elongation`, with a known length also `frameshift_variant`; at a splice site as for written-out insertions |
| inversion or breakend that cuts the transcript | `feature_truncation` |
| inversion or breakend pair inside one intron | `intron_variant` |

- **Imprecise ends** (`INFO/IMPRECISE`): FLAGS holds `imprecise`. There is no HGVS name, no position in the protein and no statement on the reading frame.
- **Splice site doubled**: if a duplication holds the border of an exon and an intact copy remains, a second splice site stands next to the first. The consequence is then not HIGH, and FLAGS holds `splice_shifted` as a hint that the site may be used.
- **Report**: symbolic alleles are not in the [report](../formate/bericht.md) yet, because without frequencies it cannot say whether one is rare. They count as not evaluated.

## Written-out indels

Two points also change long indels with a sequence, by the rules 116 only:

- **Whole exon deleted** (`ANNO_EXON_WEG`): if a deletion takes a whole exon but leaves the two intron bases next to it, the exon is lost all the same. The consequence then holds `splice_acceptor_variant` and `splice_donor_variant`. VEP names only the change in the exon.
- **Whole exon duplicated** (`ANNO_EXON_DOPPELT`): a written-out insertion of 30 bases or more that is a second copy of a whole exon with both splice sites gets the consequence of the duplication. VEP judges only the place where it stands, mostly `intron_variant`. If only one border of an exon is doubled, the consequence stays as in VEP, because it is open which splice site the cell uses.

## Differences from VEP 116

VEP calculates structural variants on a separate, coarser path. It names no lost splice sites, gives an inversion or a breakend that cuts a gene the impact MODIFIER, and extends an insertion by one base. EXON and INTRON stay empty there for large deletions and duplications.

## Check

`anno-wgs-validate sv` ([command](../befehle/validate.md)) does without VEP. It puts simulated events into the chromosome, reads the mRNA from the result as the cell does (from the start of the transcript, out at a donor, in at the next acceptor), translates it and compares protein and splice junctions with the output. Every event is also checked on the opposite strand. On all chromosomes none of 960,213 statements was wrong; 40,865 cases cannot be decided this way (`validation/results/strukturvarianten`).
