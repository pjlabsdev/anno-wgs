# Run log `genome.log.v1`

Every run of `anno-wgs annotate` writes two files with the same content next to the output, line by line at once, so that an interrupted run stays readable too:

- `PREFIX.log.jsonl`: one JSON object per line, for programs
- `PREFIX.log.txt`: the same events as text, for people

`PREFIX` is the output without `.vcf.gz`, `.vcf` or `.bcf`, or the value of `--log`. `ANNO_PROTOKOLL=0` turns the run log off; the VCF output is byte-identical with and without it.

## Fields of every line

| Field | Content |
|---|---|
| `schema` | always `genome.log.v1` |
| `seq` | running number from 1 |
| `t` | seconds since the start of the program |
| `kind` | kind of event (below) |

## Kinds

| `kind` | Fields | When |
|---|---|---|
| `header` | `tool`, `version`, `commit`, `platform` (`os`, `arch`, `cpus`), `mode`, `command` (file names only), `parameters`, `environment_set` (`ANNO_*` that are set), `defaults` (every switch with its default), `inputs` | once at the start |
| `decision` | `step`, `subject`, `decision`, `reason`, `values` | every choice the program makes: which pack files, HCSQ on or off, level of the output |
| `begin` / `end` | `step`; for `end` also `seconds`, `peak_mb`, `counts` | steps `transcripts`, `packs`, `annotate` |
| `progress` | `step`, `done`, `total` (bases of the main chromosomes), `eta_s`, `values` (`lines_read`, `at`) | at most every 10 s |
| `trace` | `subject`, `what`, `values` | every output line of a site followed with `--trace` |
| `warn`, `note` | `step`, `text` | notes |
| `error` | `code`, `message`, `what`, `cause`, `fix` | end with an [error code](../fehler.md) |
| `end_run` | `ok`, `seconds`, `peak_mb`, `outputs` | last line |

`inputs` gives for each input `role` (`input`, `transcripts`, `reference`, `gnomad`, `clinvar`, `rsid`), `name`, `bytes` and `crc32`. Files over 256 MiB are checked only over the first and last 16 MiB (`crc32_scope`), so that reference and packs are not read in full a second time.

## Counts of `annotate`

`lines_in` = `lines_out` (otherwise a warning). `lines_without_reference` are lines on chromosomes the reference does not have; they pass on without CSQ. Every allele on lines with a reference is either `alleles_annotated` or `alleles_skipped_symbolic` (`*`, or a structural variant without a known end); `alleles_structural` counts the [structural variants](../verfahren/strukturvarianten.md) among the annotated ones. Also `csq_entries`, `hcsq`, `gnomad_hits`, `clinvar_hits`, `rsid_hits`.

## Privacy

Sample columns and genotypes are never in the run log, not in `trace` lines either (only columns 1 to 8 there). Paths appear only as file names. `anno-wgs diag` packs only the run log and the version.
