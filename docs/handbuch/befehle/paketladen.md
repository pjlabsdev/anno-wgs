# anno-wgs pack

Loads, checks and renews the data pack. Every program version knows its pack: the built-in manifest (`pakete/manifest.json`) lists each file with size, SHA-256, release and license.

```sh
anno-wgs pack load <folder> [--rsid] [--grch37] [--replace] [--source <url|folder>] [--log <prefix>]
anno-wgs pack check <folder> [--rsid] [--grch37] [--quick] [--json]
anno-wgs pack list [--json]
anno-wgs pack clinvar <folder> [--source <url|clinvar.vcf.gz>] [--log <prefix>]
```

The German names work too: `paket laden`, `pruefen`, `liste`, `--ersetzen`, `--quelle`, `--schnell`.

| Group | Content | Size |
|---|---|---|
| base pack | GENCODE 49, ClinVar, gnomAD joint 4.1 | 5.73 GB |
| `--rsid` | rsIDs from dbSNP 156 | 5.76 GB |
| `--grch37` | GENCODE 19 and the chain GRCh37→GRCh38 | 24 MB |

## load

- Fetches only what is missing. Files that are present are checked with SHA-256 and stay.
- Large files come in parts of 500 MB. Each part is checked and appended; only the whole, checked file gets its name. Until then the name ends in `.laden`.
- After an interruption the same command resumes at the last byte. During a run there are up to five attempts per part.
- A file with the wrong content is not overwritten unasked (NW-E018), only with `--replace`. Your own ClinVar version stays.
- `--source` takes another address or a folder with the same files (also `ANNO_PAKET_QUELLE`).
- The program loads by itself over HTTPS, with the certificates of the system and the proxy from `HTTPS_PROXY`. `ANNO_LADEN_RUST=0` uses `curl` or `wget` instead; so do processors without AES and AVX2. Only the request for the pack files is sent, never data of the user.
- Progress with bytes and time left is in the [run log](../formate/protokoll.md) (`<folder>/paket.log.jsonl` or `--log`), step `pack_download`.
- Exit status 0: complete and checked; 1: error ([NW-E017, NW-E018](../fehler.md)).

The chain GRCh37→GRCh38 is by UCSC, is free only for non-commercial use and is not distributed by us: `--grch37` loads it straight from its source (Hail). Commercial use needs a license from UCSC (https://genome.ucsc.edu/license/).

## check

Compares the folder with the manifest, with `--quick` only the sizes. Exit status 0: complete. `--json` prints `anno-wgs.pack_status.v1`: `complete`, `pack_version`, `bytes_needed`, `bytes_present`, `missing`, `mismatch` and for each file `state` (`ok`, `missing`, `mismatch`, `own_version`), `release` and `license`.

## clinvar

Loads the current ClinVar (GRCh38) from NCBI, or takes a file, and builds `clinvar.awt` from it; every block is read back. The release is in `clinvar.awt.stand.json` and in the [report](../formate/bericht.md).
