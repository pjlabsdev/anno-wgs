# Simulierte Variantengruppen (SNV, MNV, Einfügung, Löschung, Austausch) in MANE-CDS,
# 1 bis 3 Basen auseinander, auf einem oder beiden Haplotypen.
# Aufruf: haplotyp_indel_sim.py <seed> <chrom[,chrom]> <aus.vcf> <gtf ohne gz> <fasta>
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
        p=max(a+3,last+40)
        while p<b-25:
            hap=random.choice(['1|1','0|1','1|0']); q=p; rec=[]
            for _ in range(random.choice([2,2,2,3])):
                k=random.choice(['s','s','m','i','d','x'])
                r=s[q-1]
                if k=='s': v=(q,r,random.choice([x for x in 'ACGT' if x!=r])); e=q
                elif k=='m':
                    n=random.randint(2,4); rr=s[q-1:q-1+n]; aa=R(n)
                    if aa==rr: continue
                    v=(q,rr,aa); e=q+n-1
                elif k=='i': v=(q,r,r+R(random.choice([1,2,3,3,6]))); e=q
                elif k=='d': n=random.choice([1,2,3,3,6]); v=(q,s[q-1:q+n],r); e=q+n
                else:
                    n=random.randint(2,4); m=random.randint(1,5); rr=s[q-1:q-1+n]; aa=R(m)
                    if n==m: continue
                    v=(q,rr,aa); e=q+n-1
                rec.append(v); q=e+random.randint(1,3)
            for v in rec: o.write(f'{c}\t{v[0]}\t.\t{v[1]}\t{v[2]}\t.\tPASS\t.\tGT\t{hap}\n')
            last=q; p=q+random.randint(30,60)
