# Table `.awt`

Magic `AWGTAB1` or `AWGTAB2`. Lines with chromosome, position, REF, ALT and free fields (ClinVar: ID and INFO; dbSNP: list of rsIDs), kept byte by byte. Format 2: streams as in the [gnomAD pack](agp.md), A/C/G/T SNVs as one code byte, rsID lists relative to the line before.

Blocks that span more than 5 Mb (ClinVar) are unpacked as a whole and shared between the threads; only one thread unpacks each block.
