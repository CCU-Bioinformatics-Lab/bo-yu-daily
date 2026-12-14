"""X1: consecutive SNV pairs <=1 kb apart by distance bin: same label, same hap, repeats, ref strand, TCW, substitutions.
usage: python3 gaps_close.py <snv_table.tsv>"""
import sys, collections
rows=[l.rstrip('\n').split('\t') for l in open(sys.argv[1])]; H=rows[0]; rows=[dict(zip(H,r)) for r in rows[1:]]
for setn, sel in (('bench',lambda r:r['in_bench']=='1'),('union',lambda r:True)):
    d=collections.defaultdict(list)
    for r in rows:
        if sel(r): d[r['chrom']].append((int(r['pos']),r))
    pairs=[]
    for c,v in d.items():
        v.sort(key=lambda x:x[0])
        for (a,ra),(b,rb) in zip(v,v[1:]):
            g=b-a; k='1' if g==1 else '2-10' if g<=10 else '11-100' if g<=100 else '101-1000' if g<=1000 else None
            if k: pairs.append((k,ra,rb))
    for k in ('1','2-10','11-100','101-1000'):
        P=[p for p in pairs if p[0]==k]
        same=sum(p[1]['label']==p[2]['label']!='' for p in P); both=sum(p[1]['label']!='' and p[2]['label']!='' for p in P)
        sh=sum(p[1]['bench_hap']==p[2]['bench_hap'] and p[1]['bench_hap'] in('1','2') for p in P); bh=sum(p[1]['bench_hap'] in('1','2') and p[2]['bench_hap'] in('1','2') for p in P)
        tr=sum('1' in (p[1]['trhomo'],p[2]['trhomo']) for p in P); lm=sum('1' in (p[1]['lowmap'],p[2]['lowmap'],p[1]['segdup'],p[2]['segdup']) for p in P)
        st=sum(p[1]['strand']==p[2]['strand'] and p[1]['strand'] in 'CG' for p in P); cg=sum(p[1]['strand'] in 'CG' and p[2]['strand'] in 'CG' for p in P)
        tcw=sum(int(p[1]['tcw'])+int(p[2]['tcw']) for p in P)
        sub=collections.Counter(p[1]['context'][1:6] for p in P)+collections.Counter(p[2]['context'][1:6] for p in P)
        print(f"{setn} gap {k}: n={len(P)} sameLabel {same}/{both} sameHap {sh}/{bh} TR/homo {tr} lowmap/segdup {lm} sameRefStrand {st}/{cg} TCW {tcw}/{2*len(P)} {dict(sub.most_common())}")
