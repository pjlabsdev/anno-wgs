# Simulierte Rasterverschiebungen in MANE-CDS, 1 bis 100 Basen auseinander: meist stellt die
# letzte das Leseraster wieder her, manchmal nicht; dazwischen SNVs, MNVs und Indels zu 3 Basen.
# Aufruf: haplotyp_raster_sim.py <seed> <chrom[,chrom]> <aus.vcf> <gtf ohne gz> <fasta>
import sys,random
seed,chroms,out,gtf,fasta=int(sys.argv[1]),sys.argv[2].split(','),*sys.argv[3:6]
random.seed(seed)
fai={l.split('\t')[0]:l.split('\t') for l in open(fasta+'.fai')}
f=open(fasta,'rb')
def chrom(c):
    n,o,b,w=map(int,fai[c][1:5]); f.seek(o); return f.read(n//b*w+n%b).replace(b'\n',b'').upper().decode()
iv={}
for l in open(gtf):
    c=l.split('\t')
    if c[2]=='CDS' and 'MANE_Select' in c[8] and c[0] in chroms: iv.setdefault(c[0],set()).add((int(c[3]),int(c[4])))
o=open(out,'w'); o.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'+''.join(f'##contig=<ID={c},length={fai[c][1]}>\n' for c in chroms)+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')
R=lambda k:''.join(random.choice('ACGT') for _ in range(k))
for c in chroms:
    s=chrom(c); last=0
    for a,b in sorted(iv[c]):
        p=max(a+3,last+150)
        while p<b-30:
            hap=random.choice(['1|1','0|1','1|0']); q=p; rec=[]; raster=0
            def indel(q,d):
                r=s[q-1]
                return ((q,r,r+R(d)),q) if d>0 else ((q,s[q-1:q-d],r),q-d)
            for i in range(random.choice([2,2,2,3])):
                # die letzte hebt meist auf
                d=random.choice([1,2,4,5,-1,-2,-4,-5])
                if i and random.random()<0.9: d=random.choice([x for x in (1,2,4,5,-1,-2,-4,-5) if (x+raster)%3==0] or [d])
                v,e=indel(q,d); rec.append(v); raster=(raster+d)%3; q=e+random.randint(1,40)
                if raster and random.random()<0.4:
                    k=random.choice('ssmi')
                    if k=='s': r=s[q-1]; v,e=(q,r,random.choice([x for x in 'ACGT' if x!=r])),q
                    elif k=='m':
                        rr=s[q-1:q+1]; aa=R(2)
                        if aa==rr: continue
                        v,e=(q,rr,aa),q+1
                    else: v,e=indel(q,random.choice([3,-3]))
                    rec.append(v); q=e+random.randint(1,40)
                if not raster: break
            if rec[-1][0]+len(rec[-1][1])<b-3:
                for v in rec: o.write(f'{c}\t{v[0]}\t.\t{v[1]}\t{v[2]}\t.\tPASS\t.\tGT\t{hap}\n')
                last=q
            p=max(p,q)+random.randint(130,200)
