# Speed: pipeline and measurement

Reading, annotating (blocks of 20,000 lines, several threads) and writing run at the same time; the output keeps the order of the input. For each block only the gnomAD, ClinVar and rsID entries at the sites wanted are unpacked.

Whole HG002 (4,048,342 lines, cloud with 4 cores, base pack and full rsIDs, gz level 6): 12:51 as of 5 December 2026, 0:59 as of 8 December 2026, unpacked output identical. Every change made for speed has a [switch](../schalter.md) that restores the old way byte for byte.
