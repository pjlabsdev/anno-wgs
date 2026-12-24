#!/usr/bin/env python3
"""Baut pakete/mirna.tsv: reife miRNA (Merkmal `miRNA` in RefSeq, Koordinaten aus miRBase).

mirna_tabelle.py GRCh38.gff.gz GRCh37.gff.gz > pakete/mirna.tsv
Quellen (NCBI, frei): https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/
  GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz
  GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.gff.gz
"""
import gzip
import sys

print("# reife miRNA: Build, Chromosom, Strang, Beginn, Ende (1-basiert, inklusive)")
for build, pfad in zip(("38", "37"), sys.argv[1:3]):
    zeilen = set()
    for l in gzip.open(pfad, "rt"):
        if l.startswith("#!annotation-source"):
            print(f"# GRCh{build}: {l.split(' ', 1)[1].strip()}")
        t = l.split("\t")
        if len(t) == 9 and t[2] == "miRNA" and t[0].startswith("NC_0000"):
            n = int(t[0][3:].split(".")[0])
            zeilen.add((n, int(t[3]), int(t[4]), t[6]))
    for n, a, b, s in sorted(zeilen):
        print(build, {23: "X", 24: "Y"}.get(n, n), s, a, b, sep="\t")
