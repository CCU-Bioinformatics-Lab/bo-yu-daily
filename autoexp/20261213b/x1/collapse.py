"""X1: how much of the multi-SNV-read excess is explained by sub-kb clusters (DBS, APOBEC omikli/kataegis)?
Collapse SNVs closer than G bp into one event; recompute >=3 share (fixed read length) and cis-cluster fraction.
usage: python3 collapse.py <snv_table.tsv>"""
import sys, collections, numpy as np
rows=[l.rstrip('\n').split('\t') for l in open(sys.argv[1])]; H=rows[0]; rows=[dict(zip(H,r)) for r in rows[1:]]
def share(d,L,reps=20):
    g=np.random.default_rng(7); n3=n2=t=0
    for v in d.values():
        a=np.array(sorted(v))
        for _ in range(reps):
            s=a-g.integers(0,L,len(a)); k=np.searchsorted(a,s+L)-np.searchsorted(a,s); n3+=(k>=3).sum(); n2+=(k>=2).sum(); t+=len(a)
    return n2/t, n3/t
for setn, sel in (('bench',lambda r:r['in_bench']=='1'),('union',lambda r:True)):
    d=collections.defaultdict(list)
    for r in rows:
        if sel(r) and r['chrom']!='chrY': d[r['chrom']].append(int(r['pos']))
    n=sum(len(v) for v in d.values())
    for G in (0,10,1000,2000,10000):
        e={}; inclus=0
        for c,v in d.items():
            v=sorted(v); out=[]; grp=[v[0]]
            for p in v[1:]:
                if p-grp[-1]<=G: grp.append(p)
                else: out.append(grp); grp=[p]
            out.append(grp); e[c]=[g[0] for g in out]; inclus+=sum(len(g) for g in out if len(g)>1)
        ne=sum(len(v) for v in e.values())
        s2,s3=share(e,36000); u2,u3=share(e,111000)
        print(f"{setn} collapse<={G}bp: events {ne}/{n} SNVs_in_multiSNV_events {inclus} ({inclus/n:.3f})  >=2@36kb {s2:.4f} >=3@36kb {s3:.4f} >=3@111kb {u3:.4f}")
    # cis cluster calibration: SNV with a neighbour within 1 kb -> distances
    ds=[b-a for v in d.values() for a,b in zip(sorted(v),sorted(v)[1:]) if b-a<=1000]
    q=np.percentile(ds,[25,50,75,90]); print(f"{setn} gaps<=1kb n={len(ds)} quartiles/p90 {q}")
