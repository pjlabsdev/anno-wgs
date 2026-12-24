# anno-wgs annotate

```sh
anno-wgs annotate --fasta <ref.fa> -i <in.vcf[.gz]|in.bcf> -o <out.vcf[.gz]|out.bcf|-> \
  [--pack <folder>] [--gtf <gencode.gtf.gz>] [--gnomad <gnomad.agp>] \
  [--clinvar <clinvar.awt>] [--rsid <rsid.awt>] [--chain <chain.gz>] [--rules 116|105] [--threads N] \
  [--log <prefix>] [--trace <chr:pos|rsID,...>] [--report] [--sample <name>]
anno-wgs report <out.vcf.gz> [--sample <name>] [--prefix <prefix>] [--threads N]
anno-wgs diag <prefix>
anno-wgs --version
```

| Option | Meaning |
|---|---|
| `--fasta` | reference GRCh38 or GRCh37 (FASTA with `.fai`), required; the build is recognised ([GRCh37](../verfahren/grch37.md)) |
| `-i`, `--input` | input VCF, VCF.gz (BGZF or ordinary gzip) or BCF, required |
| `-o`, `--output` | output by file name: `.bcf`, `.vcf.gz` (BGZF), otherwise VCF; `-` = standard output. Written as `<output>.part` and renamed when complete; must not be the input |
| `--pack` | [data pack folder](../formate/paketordner.md): transcripts, gnomAD, ClinVar, rsIDs, unless given on their own |
| `--gtf` | GENCODE transcripts (GTF, also shortened by `anno-wgs-paket transkripte`) |
| `--gnomad` | [gnomAD pack](../formate/agp.md) |
| `--clinvar`, `--rsid` | [tables](../formate/awt.md) |
| `--chain` | chain GRCh37→GRCh38 (UCSC chain, gz); needed only for GRCh37 with gnomAD, ClinVar or rsIDs |
| `--rules` | consequences as VEP 116 (default) or VEP 105 |
| `--threads` | worker threads (default: all cores) |
| `--log` | prefix of the [run log](../formate/protokoll.md); default: output without `.vcf.gz`/`.bcf` (`out.vcf.gz` → `out.log.jsonl`, `out.log.txt`); with `-o -` only if `--log` is given |
| `--trace` | follow sites (`chr17:43045712`, `rs80357906`, separated by commas; also `ANNO_TRACE`): their finished columns 1 to 8 go into the run log |
| `--report` | write [report part, result page and list of findings](../formate/bericht.md) after the run |
| `--sample` | sample for the report (default: the first) |

The German names `--paket`, `--kette` and `--regeln` work too.

At the end standard error shows counts: lines, annotated and skipped alleles, CSQ entries, hits in gnomAD, ClinVar and dbSNP, run time. A warning before them names lines without annotation: REF does not match the reference, chromosome missing in the reference, or line not readable. `ANNO_ZEIT=1` adds the computing time per step.

What goes into the output: [output VCF](../formate/ausgabe.md). Every run writes a [run log](../formate/protokoll.md); if it ends with an error, the log and standard error show an [error code](../fehler.md).

## anno-wgs diag

`anno-wgs diag out` packs `out.log.jsonl`, `out.log.txt` and the program version into `out.diag.tar`, to attach to a bug report. The file contains no results and no genotypes; paths appear only as file names.
