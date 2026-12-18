"""Real HG008 site errors of truncal SNVs split by whether the region is really 1+1 (the other haplotype has reads) or 2+0 (copy-neutral LOH; table only says total copy 2).
Filter uses read balance only, never the SNV's own alt share. usage: python3 true11.py <snv_table> <reads_dir>"""
import sys, collections, numpy as np
tab, rd = sys.argv[1:3]; T = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f))
    if r['cls'] == 'truncal' and r['tcn'] == '2' and r['bench_hap'] in ('1', '2'): T[f[0], f[1]] = r
for pl in ('ONT', 'PacBio'):
    c = collections.defaultdict(collections.Counter)
    for l in open(f'{rd}/{pl}.reads.tsv'):
        f = l.rstrip('\n').split('\t')
        if f[5] == '0': continue
        for x in f[9].split(','):
            p, s = x.split(':'); k = (f[1], p)
            if k in T: q = c[k]; o = f[5] == T[k]['bench_hap']; q['own' if o else 'oth'] += 1; q[('o' if o else 'x') + s] += 1
    S = {k: q['oth'] / (q['own'] + q['oth']) for k, q in c.items() if q['own']}
    # regional share of the other haplotype: median over truncal SNVs within 2 Mb, so one odd site cannot move itself between groups
    by = collections.defaultdict(list)
    for k in S: by[k[0]].append((int(k[1]), S[k], k))
    reg = {}
    for ch, v in by.items():
        v.sort(); P = np.array([x[0] for x in v]); Q = np.array([x[1] for x in v])
        for p, _, k in v: m = abs(P - p) < 2e6; reg[k] = np.median(Q[m])
    for lab, f in (('all total copy 2', lambda x: True), ('2+0 (other hap < .1)', lambda x: x < .1), ('1+1 (.35-.65)', lambda x: .35 <= x <= .65), ('between', lambda x: .1 <= x < .35 or x > .65)):
        g = [k for k, q in c.items() if k in reg and f(reg[k]) and q['oR'] + q['oA'] >= 10]
        r = np.array([c[k]['oR'] for k in g], float); n = np.array([c[k]['oR'] + c[k]['oA'] for k in g], float); e = r / n; out = e > .3; a, b = r[~out], n[~out]; mu = a.sum() / b.sum()
        V = (((a - b * mu) ** 2).sum() - (b * mu * (1 - mu)).sum()) / (b * (b - 1)).sum()
        print(f'{pl:6s} {lab:22s} sites {len(g):5d} | >.1 {np.mean(e>.1):.4f} >.2 {np.mean(e>.2):.4f} >.3 {out.mean():.4f} ({out.sum()}) mean of those {e[out].mean() if out.any() else 0:.2f} | rest: mean {mu:.4f} extra-variance {max(V,0)/mu**2:.2f}')
        if lab[:3] == '1+1': print('   >.3:', ' '.join(f'{k[0]}:{k[1]}({r_:.2f},n{int(n_)},rep{T[k]["trhomo"]})' for k, r_, n_ in zip(g, e, n) if r_ > .3))
