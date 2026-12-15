"""Median per-variant error by class (tcn2, >=10 HP reads on each hap) from <scan_dir>/per_variant.tsv.
usage: python3 pv_median.py <scan_dir> > pv_median.txt"""
import sys, collections, statistics
V = {}
for l in open(f'{sys.argv[1]}/variants.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[0] != 'vid': V[f[0]] = f[12]
d = collections.defaultdict(lambda: ([], []))
for l in open(f'{sys.argv[1]}/per_variant.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'platform': continue
    cA, cR, cO, oA, oR, oO = map(int, f[4:10])
    if cA + cR < 10 or oA + oR < 10: continue
    k = f[2] if f[2] != 'SNV' else ('SNV truncal' if V[f[1]] == 'truncal' else 'SNV other')
    for kk in (k, 'indel all') if k.startswith('indel') else (k,):
        d[(f[0], f[3], kk)][0].append(cR / (cA + cR)); d[(f[0], f[3], kk)][1].append(oA / (oA + oR))
print('platform mode class n median_a>r% median_r>a% p75_a>r% p75_r>a%')
for k in sorted(d):
    a, b = d[k]; q = lambda v: sorted(v)[int(0.75 * (len(v) - 1))]
    print(*k, len(a), f'{100 * statistics.median(a):.1f}', f'{100 * statistics.median(b):.1f}', f'{100 * q(a):.1f}', f'{100 * q(b):.1f}')
