"""Erzeugt die kleinen, frei verteilbaren Regressionsdaten unter tests/data.

Quelle: GRCh38 (gemeinfrei), GENCODE 39 (frei), gnomAD 4.1 Exome mit VEP 105
(CC0). Ausschnitt chr21:44.200.000-44.500.000.

Aufruf: python3 testdaten.py <GRCh38.fa (mit .fai)> <gencode.v39.gtf.gz> <ex21.vep.tsv.gz> <zielordner>
"""
import gzip, random, sys, collections, subprocess

fa, gtf, vep, out = sys.argv[1:5]
CHR, LO, HI = "chr21", 44_200_000, 44_500_000
seq = subprocess.run(["samtools", "faidx", fa, f"{CHR}:{LO}-{HI}"], capture_output=True, text=True, check=True).stdout
with gzip.open(f"{out}/chr21_44.2-44.5M.fa.gz", "wt") as f:
    f.write(seq)

keep = set()
lines = []
for l in gzip.open(gtf, "rt"):
    if l.startswith("#"):
        continue
    t = l.split("\t")
    if t[0] != CHR:
        continue
    if t[2] == "transcript" and int(t[3]) >= LO + 6000 and int(t[4]) <= HI - 6000:
        keep.add(t[8].split('transcript_id "')[1].split('"')[0])
for l in gzip.open(gtf, "rt"):
    t = l.split("\t")
    if len(t) > 8 and t[0] == CHR and 'transcript_id "' in t[8] and t[8].split('transcript_id "')[1].split('"')[0] in keep:
        lines.append(l)
with gzip.open(f"{out}/gencode39_ausschnitt.gtf.gz", "wt") as f:
    f.writelines(lines)
ids = {k.split(".")[0] for k in keep}

random.seed(21)
groups = collections.defaultdict(list)
for l in gzip.open(vep, "rt"):
    if l.startswith("#"):
        continue
    t = l.rstrip("\n").split("\t")
    if len(t) < 5:
        continue
    p = int(t[1])
    if p < LO + 1100 or p > HI - 1100:
        continue
    ents = [e for e in t[4].split(",") if len(e.split("|")) > 20 and e.split("|")[6] in ids]
    if not ents:
        continue
    cls = "snv" if len(t[2]) == len(t[3]) == 1 else "indel"
    for e in ents:
        groups[(e.split("|")[1], cls)].append((t[0], t[1], t[2], t[3], e))
rows = []
for k, v in sorted(groups.items()):
    rows += v[:4] + random.sample(v[4:], min(len(v) - 4, 4)) if len(v) > 4 else v
with gzip.open(f"{out}/gnomad41_vep105_erwartet.tsv.gz", "wt") as f:
    f.write("#CHROM\tPOS\tREF\tALT\tCSQ (gnomAD 4.1, VEP 105, ein Transkript je Zeile)\n")
    for r in rows:
        f.write("\t".join(r) + "\n")
print(len(keep), "Transkripte,", len(rows), "erwartete Paare,", len(groups), "Gruppen")
