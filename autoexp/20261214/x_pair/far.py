"""x_pair: real truncal x truncal pair read patterns excluding close pairs (<= 50 bp), vs independence expectation from
own-HP ref rates. usage: python3 far.py [data_hp pairs labels]"""
import csv, sys
B = '/bip8_disk/boyu114/hg008_haploclone'
dhp, pairs, labels = sys.argv[1:4] if len(sys.argv) > 3 else (f'{B}/c4/data_hp.tsv', f'{B}/c4/pairs.tsv', f'{B}/input/labels.tsv')
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
D = {r['mutation_id']: r for r in rd(dhp)}; lab = {r['mutation_id']: r['layer'] for r in rd(labels)}
def own(r):
    h = r['snv_hp']
    if h not in ('HP1', 'HP2'): return None
    o = 'hp1' if h == 'HP1' else 'hp2'; return int(r['ref_' + o]), int(r['alt_' + o])
def pos(m): c, p = m.rsplit('_', 3)[:2]; return c, int(p)
for name, cond in (('<=50 bp', lambda d: d <= 50), ('>50 bp', lambda d: d > 50)):
    c = [0, 0, 0, 0]; e00 = ed = 0
    for p in rd(pairs):
        i, j = p['mutation_i'], p['mutation_j']
        if lab.get(i) == 'truncal' == lab.get(j) and i in D and j in D and own(D[i]) and own(D[j]) and cond(abs(pos(i)[1] - pos(j)[1])):
            n = [int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')]; t = sum(n)
            ri = own(D[i])[0] / max(1, sum(own(D[i]))); rj = own(D[j])[0] / max(1, sum(own(D[j])))
            c = [a + b for a, b in zip(c, n)]; e00 += t * ri * rj; ed += t * (ri + rj - 2 * ri * rj)
    T = sum(c)
    print(f'{name}: reads {T}; err/read {(T - c[0]) / T:.4f}; 10+01 {(c[1] + c[2]) / T:.4f} (indep exp {ed / T:.4f}); 00 {c[3] / T:.4f} (indep exp {e00 / T:.5f}, ratio {c[3] / max(e00, 1e-9):.1f})')
