# gnomAD pack `.agp`

Magic `AWGPAK1` (format 1, columns per block with LZMA2) or `AWGPAK2` (format 2). gnomAD joint v4.1 exactly, all variants with AC > 0 (736,080,165).

Format 2: blocks of 65,536 entries (rare part: 4096), in each block columns as streams (position, REF/ALT, filter, AC, AN, nhomalt, FAF, grpmax, group AC/AN), each column with the fastest codec within 1.6 times the smallest: raw, LZMA2, rANS order 0 or 1 (own codec, `src/rans.rs`). Numbers are split into byte planes (`src/spalte.rs`). A bit field per entry marks the groups with AC > 0. An index at the end of the file gives the chromosome, first and last position of each block.

Split packs: see [splitting](../verfahren/zweiteilung.md).
