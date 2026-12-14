"""X1: are VAFs of SNVs in one sub-kb cluster independent draws? Within-cluster VAF variance vs binomial expectation.
Clusters: consecutive SNVs <=1 kb apart, >=3 SNVs, all same benchmark hap. Counts from reads spanning >=2 SNVs
(for clustered SNVs that is ~all reads). usage: python3 focus_vaf.py <snv_table.tsv> <reads_dir> PLATFORM"""
import sys, collections, numpy as np
tab, rdir, plat = sys.argv[1:4]
S = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f)); S[(r['chrom'], int(r['pos']))] = r
cnt = collections.defaultdict(lambda: [0, 0])
for l in open(f'{rdir}/{plat}.reads.tsv'):
    f = l.split('\t')
    for x in f[8].rstrip('\n').split(','):
        p, s = x.split(':')
        if s in 'AR': cnt[(f[1], int(p))][s == 'A'] += 1
d = collections.defaultdict(list)
for (c, p), r in S.items():
    if r['in_bench'] == '1': d[c].append(p)
obs = []; exp = []; nclu = 0
for c, v in d.items():
    v.sort(); grp = [v[0]]
    for p in v[1:] + [10**12]:
        if p - grp[-1] <= 1000: grp.append(p); continue
        if len(grp) >= 3 and len({S[(c, q)]['bench_hap'] for q in grp}) == 1:
            n = np.array([sum(cnt[(c, q)]) for q in grp]); a = np.array([cnt[(c, q)][1] for q in grp])
            if (n >= 10).all():
                f_ = a / n; pbar = a.sum() / n.sum()
                obs.append(f_.var(ddof=1)); exp.append(np.mean(pbar * (1 - pbar) / n)); nclu += 1
        grp = [p]
obs, exp = np.array(obs), np.array(exp)
print(plat, 'clusters', nclu, 'median within-cluster VAF var', f'{np.median(obs):.4f}', 'binomial-independent expectation', f'{np.median(exp):.4f}', 'ratio median', f'{np.median(obs / exp):.2f}')
