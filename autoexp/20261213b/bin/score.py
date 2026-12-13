"""Score feature check 1 (HP). Per tree and arm: K right (#inferred clones == #true clones), one-to-one (every inferred clone's
majority true clone distinct and vice versa, same count), exact tree (one-to-one AND each true clone's parent maps to the
inferred parent; truncal parent root). Paired exact McNemar of each arm vs nohp. usage: python3 score.py > summary.txt"""
import csv, glob, re, sys, collections
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
from eval_diplosim_haploclone import newick_parents, evaluate
D = '/bip8_disk/boyu114/feature_eval_20261212_data/hp'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
ARMS = ['nohp', 'hp', 'hp_a1']
def score(W, arm):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    tp = {r['clone']: r['parent'] for r in tsv(f'{W}/in/truth_tree.tsv')}
    ic = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/{arm}_map.tsv')}
    ip = newick_parents(open(f'{W}/{arm}_map.nwk').read())
    bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): bi[c][tc[m]] += 1; bt[tc[m]][c] += 1
    kt, ki = len(bt), len(bi)
    im = {c: x.most_common(1)[0][0] for c, x in bi.items()}; tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}
    o2o = ki == kt and len(set(im.values())) == ki and len(set(tm.values())) == kt
    exact = False
    if o2o:
        inv = {t: c for c, t in im.items()}; mapped = set(inv.values())
        def ok(t):
            par = ip.get(inv[t])
            if tp[t] == 'root': return par is None or par not in mapped
            return par == inv.get(tp[t])
        exact = all(ok(t) for t in bt)
    r = evaluate(f'{W}/in', f'{W}/{arm}_map.tsv', f'{W}/{arm}_map.nwk')
    return dict(k=int(ki == kt), o2o=int(o2o), exact=int(exact), ki=ki, kt=kt, ari=r['ari'])
def p2(b, c):
    n = b + c; k = min(b, c); return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
if __name__ == "__main__":
    res = {}
    for W in sorted(glob.glob(f'{D}/s*'), key=lambda w: int(w.split('/s')[-1])):
        if all(glob.glob(f'{W}/{a}_map.nwk') for a in ARMS): res[W.split('/')[-1]] = {a: score(W, a) for a in ARMS}
    n = len(res); print(f'trees {n}')
    for met in ('k', 'o2o', 'exact'):
        line = f'{met:6}' + ''.join(f'  {a} {sum(v[a][met] for v in res.values())}/{n}' for a in ARMS)
        for a in ARMS[1:]:
            b = sum(v[a][met] > v['nohp'][met] for v in res.values()); c = sum(v[a][met] < v['nohp'][met] for v in res.values())
            line += f' | {a} vs nohp {b}:{c} p {p2(b, c):.2g}'
        print(line)
    print('mean ARI', '  '.join(f"{a} {sum(v[a]['ari'] for v in res.values()) / n:.3f}" for a in ARMS))
    print('inferred K (nohp/hp/hp_a1) per tree, true K:')
    for s, v in res.items(): print(' ', s, v['nohp']['kt'], [v[a]['ki'] for a in ARMS], [v[a]['exact'] for a in ARMS])
