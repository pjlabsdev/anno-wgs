# Splitting frequent and rare variants

A sample hits almost only frequent variants (HG002: 99.7 % of the alleles have a gnomAD AF ≥ 1e-4). `anno-wgs-paket zweiteilen` therefore creates two files:

- `<file>`: entries with AF ≥ 1e-4 (gnomAD 91.1 million) in blocks of 65,536, unpacked for the sites wanted while annotating.
- `<file>.selten`: all others in blocks of 4096, read only block by block at the site wanted, when the frequent part does not have the variant.

rsIDs are split by the same key (position, REF, ALT in the frequent gnomAD part). All lines of a key end up in the same part, so a collision of the check key changes no result. The result is byte-identical to the pack that is not split. Packs and tables open `.selten` by themselves.
