# Error codes

When a run ends with an error, standard error shows `anno-wgs: error NW-E…: <message>` and below it what to do; the [run log](formate/protokoll.md) has the same as an `error` line. Exit status 1, or 2 for a wrong call. A code never changes its meaning.

## NW-E001
Wrong call: an argument is missing, an option is unknown or a value is invalid. `anno-wgs` without arguments shows the usage; [annotate](befehle/annotate.md) describes every option.

## NW-E010
Input file missing: there is no VCF, GTF, FASTA or pack file at the path. Check the path; put paths with spaces in quotes.

## NW-E011
Input file empty (size 0), mostly an interrupted download or copy. Load the file again.

## NW-E012
Folder instead of a file, or with `--pack` a file instead of the folder.

## NW-E013
Data pack incomplete: the transcript file `*.gtf.gz` is missing in the [pack folder](formate/paketordner.md). Load the whole pack with `anno-wgs pack load FOLDER`, or give `--gtf`.

## NW-E014
Input or pack damaged: invalid VCF/BCF, wrong pack format or truncated file. Load the file again; `anno-wgs pack check FOLDER` checks a pack.

## NW-E015
Reading or writing failed: drive disconnected, network drive gone or disk full. Copy to a local disk with free space and start again.

## NW-E016
Genome build not supported: VCF or FASTA are on neither GRCh38 nor GRCh37 (recognised by the lengths of the main chromosomes), mix contigs of two builds, or VCF and reference are on different builds. Give VCF and reference of the same build; convert other builds first. `ANNO_BUILD_PRUEFEN=0` turns the check off (GRCh38 is then assumed).

## NW-E017
Data pack cannot be loaded: no connection, a proxy or firewall blocks the address, or the source does not have the file. Check the connection and run the same command again; it resumes. `--source` also takes a local folder ([pack](befehle/paketladen.md)).

## NW-E018
A pack file does not match the manifest: damaged transfer, outdated or changed file. `anno-wgs pack load FOLDER --replace` loads it again.

## NW-E020
Result or run log cannot be written: the output folder does not exist or is write protected.

## NW-E021
`anno-wgs diag` does not find `PREFIX.log.jsonl` or `PREFIX.log.txt`. Give the prefix of the output (`out.vcf.gz` → `out`).

## NW-E022
Output is the input: `-i` and `-o` point to the same file, and the input would be overwritten. Choose another name for `-o`.

## NW-E099
Internal error (a bug). Send the diagnosis file (`anno-wgs diag PREFIX`) with a description to the issue tracker.
