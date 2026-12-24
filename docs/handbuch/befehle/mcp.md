# anno-wgs mcp

```sh
anno-wgs mcp
```

Starts a Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line, protocol version 2025-06-18), so that Claude and other agents can use anno-wgs. Entry for Claude Desktop or Claude Code:

```json
{"mcpServers": {"anno-wgs": {"command": "/path/to/anno-wgs", "args": ["mcp"]}}}
```

The server works only on this computer: it starts `anno-wgs annotate` as a child process and reads files; nothing goes to the network. It shows the same data as the output VCF and the [run log](../formate/protokoll.md). From the output it gives only columns 1 to 8, never sample columns or genotypes. The only action that changes something is `run_cancel`. Runs started by the server end with it.

Resources: all manual pages (`anno-wgs://handbuch/<page>`, German with `.de` at the end) and the run logs of the runs started here.

## run_start

Starts [annotate](annotate.md). Arguments: `input`, `output`, `fasta` (required), `pack` (pack folder), `gtf`, `gnomad`, `clinvar`, `rsid`, `rules` (`116` or `105`), `threads`, `trace` (`chr:pos` or rsIDs, separated by commas). Answer: `run_id`, `prefix`, path of the run log.

## run_status

State (`running`, `finished`, `failed`, `cancelled`, `running or interrupted`), last step, last sign of life with time left, counts of `annotate` and the error with its code. With `run_id`, or with `prefix` for any run that has a run log.

## run_cancel

Stops a run started by the server. The half-written output stays; the run log ends without `end_run`.

## result_read

Records of an output VCF with their annotation, only columns 1 to 8: `CSQ` and `HCSQ` per transcript split by field name, with `gnomAD_*`, `ClinVar_*`, `dbSNP`. Filters: `position` (`chr17:43045712`), `region` (`chr17:43044295-43125483`), `rsid`, `gene` (symbol), `consequence` (SO term, e.g. `missense_variant`); at most `limit` records (default 20), `matched` gives the number of all hits.

## log_read

Events from `PREFIX.log.jsonl`, filtered by `kind`, `step`, contained text (`contains`) and `after_seq`; at most `limit` (default 200), the last ones if there are more hits.

## explain

Everything a run recorded about a site (`chr:pos` or rsID) or a decision (`HCSQ`, `gnomad.agp`, `compression`): decisions with their reason, trace, errors and the annotated record from the output.

## version

Version and commit, schema of the run log, CSQ and HCSQ fields, supported rules and every switch with its default.
