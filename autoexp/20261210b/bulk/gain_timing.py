"""(B) Mutation timing vs copy gain in Wakhan 2+1 (and 2+0) segments, real lines. The SNV's own HP (more alt reads) is the
2-copy haplotype when its local het depth (loc_hp1/loc_hp2, oriented to the SNV's PS) is the larger one (ratio >= 1.4).
On that haplotype: hVAF ~1 = mutation before the gain (multiplicity 2), ~0.5 = after (1 of 2 copies).
Report: n SNVs on the 2-copy HP with hVAF > 0.3 and >= 8 reads; fraction with hVAF > 0.75 (pre-gain + 2-copy-LOH-like).
usage: gain_timing.py"""
import gzip, csv, bisect, collections
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
W = '/big8_disk/boyu114/benchmark_data/CASTLE/castle_benchmarks/wakhan/_profiles/wakhan_ont_{}.bed'
L = {'HCC1395': 'H1395', 'H1437': 'H1437', 'H2009': 'H2009', 'HCC1937': 'HCC1937', 'HCC1954': 'HCC1954'}
def segs(name):
    s = collections.defaultdict(list)
    for l in open(W.format(name)):
        if l[0] == '#': continue
        f = l.split('\t'); s[f[0]].append((int(f[1]), int(f[2]), int(f[3]), int(f[4])))
    for c in s: s[c].sort()
    return s
def cn(s, c, p):
    v = s.get(c, []); i = bisect.bisect_right([x[0] for x in v], p) - 1
    return (v[i][2], v[i][3]) if i >= 0 and v[i][1] >= p else None
print('line\tstate\tn_on_major_hp\tfrac_hVAF>0.75\thVAF_hist(0.3-0.45/0.45-0.6/0.6-0.75/0.75-0.9/>0.9)')
for line, wn in L.items():
    s = segs(wn); acc = collections.defaultdict(list)
    for r in csv.DictReader(gzip.open(P + line + '.snv.tsv.gz', 'rt'), delimiter='\t'):
        k = cn(s, r['chrom'], int(r['pos']))
        if k is None: continue
        st = f'{max(k)}+{min(k)}'
        if st not in ('2+1', '2+0', '3+1', '2+2'): continue
        a1, a2, r1, r2 = (int(r[x]) for x in ('hp1_alt', 'hp2_alt', 'hp1_ref', 'hp2_ref'))
        if a1 + a2 < 3: continue
        h1, h2 = float(r['loc_hp1'] or 0), float(r['loc_hp2'] or 0)
        if h1 + h2 < 50: continue
        own_hp1 = a1 >= a2; own, other = (h1, h2) if own_hp1 else (h2, h1)
        if st in ('2+1', '3+1') and own < 1.4 * other: continue  # SNV not on the gained haplotype
        a, d = (a1, a1 + r1) if own_hp1 else (a2, a2 + r2)
        if d < 8 or a / d <= 0.3: continue
        acc[st].append(a / d)
    for st, v in sorted(acc.items()):
        b = [sum(lo < x <= hi for x in v) / len(v) for lo, hi in ((0.3, 0.45), (0.45, 0.6), (0.6, 0.75), (0.75, 0.9), (0.9, 1.01))]
        print(f"{line}\t{st}\t{len(v)}\t{sum(x > 0.75 for x in v) / len(v):.3f}\t" + '/'.join(f'{x:.2f}' for x in b))
