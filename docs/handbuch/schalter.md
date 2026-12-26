# Environment variables `ANNO_*`

Every change made for speed has a switch that restores the old way; the output is then byte-identical. The switches are for measuring and are removed in the following release once the change is confirmed on unseen data.

## Measurement and output

| Variable | Effect |
|---|---|
| `ANNO_ZEIT=1` | print the computing time per step (CSQ, HCSQ, gnomAD, ClinVar, rsID, append) |
| `ANNO_GZ_STUFE=<0-9>` | level of the BGZF output (default 6) |
| `ANNO_PROTOKOLL=0` | write no [run log](formate/protokoll.md) |
| `ANNO_TRACE=<chr:pos,rsID>` | follow sites, as `--trace` |
| `ANNO_SELTEN=0` | do not open the rare part of split packs (only for measuring, changes the result) |

## Result (change the output)

| Variable | Effect with `=0` |
|---|---|
| `ANNO_HAPLOTYP` | no HCSQ |
| `ANNO_HCSQ_INDEL` | HCSQ from SNVs only, without indels and MNVs |
| `ANNO_MIRNA` | no `mature_miRNA_variant` (as before: `non_coding_transcript_exon_variant`) |
| `ANNO_MT` | mitochondria as in VEP: HGVSp partly with the nuclear codon table, ATT>ATC at the start as `start_lost` |
| `ANNO_HGVSP_PROTEIN` | HGVSp of indels and MNVs from the affected codons as in VEP, not from comparing both proteins |
| `ANNO_FOLGE` | consequence of indels and MNVs at start and stop as in VEP, not following the effect on the protein |
| `ANNO_HGVSC_ENDE` | HGVSc at the transcript end as in VEP: missing if the 3' shift goes beyond it, cut off if the variant does |
| `ANNO_HGVSC_STOPP` | intron bases after a stop codon at the very end of an exon are named `c.*1` as in VEP, not `c.N+1` |
| `ANNO_HGVSC_PHASE` | in transcripts whose CDS starts inside a codon, only SNVs count the missing bases in HGVSc, indels and introns do not, as in VEP |
| `ANNO_SPLEISS` | splice and UTR consequences of delins, MNVs and at CDS borders without UTR as in VEP |
| `ANNO_ALLEL_LINKS` | alleles are trimmed from the left first, as `--minimal` in VEP, and not left-aligned |
| `ANNO_SPLEISS_LAGE` | the consequence of an indel in a repeat follows its position in the VCF, as in VEP, without the hint `splice_shifted` |
| `ANNO_STOPP_GLEICH` | consequence of insertions at the stop codon as in VEP, which differs by strand |
| `ANNO_HGVS_WEIT` | the 3' shift for HGVSc and HGVSg ends after 1000 bases as in VEP; longer duplications are then named as insertions |
| `ANNO_FOLGE_RAND` | `start_lost` and `stop_lost` as in VEP if the variant reaches beyond the exon or the transcript, `inframe_…` for a shifted reading frame at the stop codon or in an incomplete last codon, `stop_lost` and `stop_retained_variant` also in transcripts without a stop codon |
| `ANNO_STOPP_ERGAENZEN` | if the GTF has no `stop_codon` line, the CDS ends before the stop codon, as in the GTF |
| `ANNO_SV` | symbolic alleles (`<DEL>`, `<DUP>` and so on) and breakends get no CSQ |
| `ANNO_EXON_WEG` | a deletion that removes a whole exon but leaves the two intron bases next to it keeps the consequence in the exon alone, as in VEP |
| `ANNO_EXON_DOPPELT` | a written-out insertion that duplicates a whole exon gets the consequence of its position (mostly `intron_variant`), as in VEP |
| `ANNO_UNSICHER` | the report ignores the flag `UNSURE` of the variant caller |
| `ANNO_REF_PRUEFEN` | REF is not compared with the reference; lines with a wrong REF get a CSQ as in VEP |
| `ANNO_HCSQ_RASTER` | HCSQ joins frameshifts only in the same codon, not those that restore the reading frame further on |
| `ANNO_HGVSG_REPEAT` | HGVSg without repeat notation |
| `ANNO_SEQEDITS` | reference peptide without SeqEdits (selenocysteine, initial_met) |
| `ANNO_CSQ_ERSETZEN` | an existing INFO/CSQ stays |
| `ANNO_BUILD_PRUEFEN` | do not check the build of VCF and FASTA (GRCh38 is then assumed) |
| `ANNO_LANG=de` | language of the messages on the console and first language of the [result page](formate/bericht.md) (`de` or `en`; otherwise from `LANG`, default English). The [run log](formate/protokoll.md) is always English, only the message of an error is in the chosen language |
| `ANNO_PAKET_QUELLE=<url>` | another source for [`pack load`](befehle/paketladen.md) |
| `ANNO_CLINVAR_DIREKT=0` | `pack clinvar` packs on one thread and then repacks (same file, slower) |
| `ANNO_LADEN_RUST=0` | download the data pack with curl or wget instead of the built-in HTTPS client |
| `ANNO_LADEN_PAUSE_MS=<n>` | pause before the second download attempt in milliseconds (default 1000, doubled after that) |
| `ANNO_LIFT_WIEDERHOLUNG` | GRCh37: do not check the repeat around indels in the transfer to GRCh38 ([GRCh37](verfahren/grch37.md)) |
| `ANNO_GCIO` | input and output only as VCF text/gzip |

## Speed (same output)

| Variable | Old way with `=0` |
|---|---|
| `ANNO_PIPELINE` | blocks one after another instead of a pipeline |
| `ANNO_VORLADEN` | unpack pack blocks one after another |
| `ANNO_ZUTEILER` | no reserve in the memory allocator |
| `ANNO_SPRINGEN` | read columns that are not wanted one value at a time |
| `ANNO_RANS_SCHNELL` | rANS order 0 with a check per word |
| `ANNO_BREIT_EINMAL` | unpack wide table blocks in every thread |
| `ANNO_CSQ_DIREKT` | CSQ fields through an intermediate list |
| `ANNO_CDNA_ZAHL` | sort exons per call, cDNA position through text |
| `ANNO_ORD_MERKEN` | check the exon order per call, walk through all exons |
| `ANNO_HGVSC_DIREKT` | HGVSc through `format!` |
| `ANNO_NUM_DIREKT` | EXON/INTRON, positions and numbers through `format!` |
| `ANNO_ZEILE_DIREKT` | output line and transcript name through `format!` |
| `ANNO_FMT6` | AF text through two formatting steps |
| `ANNO_FMT6_GANZ` | AF digits through `format!` instead of integers |
| `ANNO_GTF_PARALLEL` | read the GTF on one thread |

## Building packs

| Variable | Effect |
|---|---|
| `ANNO_FORMAT2=0` | write format 1 |
| `ANNO_TAB_SNV=0` | tables without the SNV code byte |
| `ANNO_SPIELRAUM=<x>` | choice of codec: the fastest within x times the smallest (default 1.6; 1.1 = old state) |
| `ANNO_WB_KLEIN=0` | LZMA dictionary always 4 MiB |
| `ANNO_GTF_KURZ=0` | `transkripte` keeps all attributes |
| `ANNO_GTF_BGZF=0` | `transkripte` writes gzip in one piece |
