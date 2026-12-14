"""M2b: per-SNV assignment limit. True CCF + true clone weights, MAP assignment of each SNV on its own-HP counts (unphased zero-alt
SNVs on total counts at CCF/2). Is the result one-to-one (each true clone's majority in its own cluster and vice versa)?
usage: python3 m2/oracle_assign.py <root with s*/in> > m2/oracle_assign.txt"""
import sys, csv, math, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
from score_arm import L, B
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def ll(a, n, p): p = min(max(p, 1e-6), 1 - 1e-6); return a * math.log(p) + (n - a) * math.log(1 - p)
root = sys.argv[1]; tot = 0
print('seed\to2o\tsizes_true\tsizes_map')
for s in L + B:
    I = f'{root}/s{s}/in'; tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    ccf = {r['clone']: float(r['true_ccf']) for r in tsv(f'{I}/truth_tree.tsv')}
    n = collections.Counter(tc.values()); w = {c: n[c] / len(tc) for c in n}
    asg = {}
    for r in tsv(f'{I}/data_hp.tsv'):
        h = r['snv_hp'].lower()
        if h == 'na': a, d, f = 0, int(r['ref_counts']), 0.5
        else: a = int(r[f'alt_{h}']); d = a + int(r[f'ref_{h}']); f = 1.0
        asg[r['mutation_id']] = max(n, key=lambda c: math.log(w[c]) + ll(a, d, f * ccf[c]))
    bt = collections.defaultdict(collections.Counter); bi = collections.defaultdict(collections.Counter)
    for m, c in asg.items(): bt[tc[m]][c] += 1; bi[c][tc[m]] += 1
    tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}; im = {c: x.most_common(1)[0][0] for c, x in bi.items()}
    o2o = len(bi) == len(bt) and len(set(tm.values())) == len(bt) and len(set(im.values())) == len(bi)
    tot += o2o
    print(s, int(o2o), dict(n), dict(collections.Counter(asg.values())), sep='\t')
print('o2o total', tot)
