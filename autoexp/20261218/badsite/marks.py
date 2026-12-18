"""Probe on REAL HG008 (ONT): can a 'bad' truncal site (own-haplotype alt->ref > .3; expected fraction 1.0) be recognised from marks other than its own alt fraction?
Truth: truncal label from clones/cells, total copy 2, benchmark haplotype. AUC of each mark, bad (> .3) vs good (<= .1), depth >= 10. Also: is the site bad in PacBio too?
usage: python3 marks.py <snv_table> <reads_dir> <fasta>"""
import sys, collections, pysam, numpy as np
from scipy.stats import mannwhitneyu
tab, rd = sys.argv[1:3]; T = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f))
    if r['cls'] == 'truncal' and r['tcn'] == '2' and r['bench_hap'] in '12' and r['bench_hap']: T[f[0], f[1]] = r
C = {}
for pl in ('ONT', 'PacBio'):
    c = C[pl] = collections.defaultdict(collections.Counter)
    for l in open(f'{rd}/{pl}.reads.tsv'):
        f = l.rstrip('\n').split('\t'); hp, v1, v2 = f[5], int(f[6]), int(f[7])
        for x in f[9].split(','):
            p, s = x.split(':'); k = (f[1], p)
            if k not in T: continue
            q = c[k]; w = 'un' if hp == '0' else 'own' if hp == T[k]['bench_hap'] else 'oth'; q[w + s] += 1; q['n'] += 1
            if w == 'own': q['inf'] += v1 + v2; q['mix'] += min(v1, v2)
fa = pysam.FastaFile(sys.argv[3]); rows = []
def e(q): return q['ownR'] / max(q['ownR'] + q['ownA'], 1)
def hom(s):
    b = m = 1
    for x, y in zip(s, s[1:]): b = b + 1 if x == y else 1; m = max(m, b)
    return m
for k, q in C['ONT'].items():
    n = q['ownR'] + q['ownA']
    if n < 10: continue
    s = fa.fetch(k[0], int(k[1]) - 11, int(k[1]) + 10).upper(); r = T[k]; own = n + q['ownD'] + q['ownO']
    rows.append((k, e(q), C['PacBio'].get(k), dict(homopolymer=hom(s), near_homopolymer=hom(s[6:15]), gc=sum(x in 'GC' for x in s), segdup=r['segdup'], lowmap=r['lowmap'], otherdiff=r['otherdiff'], trhomo=r['trhomo'],
      other_hap_alt=q['othA'] / max(q['othA'] + q['othR'], 1), unphased=q['unA'] / q['n'] + q['unR'] / q['n'], del_other=(q['ownD'] + q['ownO']) / own, depth=q['n'], absdepth=abs(q['n'] - 62), own_share=abs(n / max(n + q['othA'] + q['othR'], 1) - .5), mixed=q['mix'] / max(q['inf'], 1), few_hets=-q['inf'] / own, in_bed=-float(r['in_benchbed'] or 0))))
E = np.array([r[1] for r in rows]); bad, good = E > .3, E <= .1; print('sites', len(E), 'bad >.3:', bad.sum(), 'mid', (~bad & ~good).sum())
P = [e(r[2]) if r[2] and r[2]['ownR'] + r[2]['ownA'] >= 10 else np.nan for r in rows]; P = np.array(P); v = ~np.isnan(P)
print(f'bad in ONT: also bad (>.3) in PacBio {np.sum(P[bad & v] > .3)}/{np.sum(bad & v)}, 0.1-0.3 {np.sum((P[bad & v] > .1) & (P[bad & v] <= .3))}; good in ONT: bad in PacBio {np.sum(P[good & v] > .3)}/{np.sum(good & v)}')
print('mark\tAUC\tmedian bad\tmedian good\tmean bad\tmean good')
for m in rows[0][3]:
    x = np.array([float(r[3][m]) for r in rows]); a = mannwhitneyu(x[bad], x[good]).statistic / bad.sum() / good.sum(); print(m, f'{a:.2f}', *[f'{q:.3f}' for q in (np.median(x[bad]), np.median(x[good]), x[bad].mean(), x[good].mean())], sep='\t')
for r in sorted(rows, key=lambda r: -r[1])[:60]: print(*r[0], f'{r[1]:.2f}', 'PB', f'{e(r[2]):.2f}' if r[2] else 'NA', dict(C['ONT'][r[0]]), r[3]['segdup'], r[3]['trhomo'], r[3]['homopolymer'])
