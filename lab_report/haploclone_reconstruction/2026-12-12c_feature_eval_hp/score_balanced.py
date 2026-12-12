"""Balanced set: first 25 linear + first 25 branching seeds (seed order). Arms nohp vs hp. usage: python3 score_balanced.py"""
import glob, collections
from score import score, D, tsv, p2
def shape(W):
    tt = tsv(f'{W}/in/truth_tree.tsv'); trunk = next(r['clone'] for r in tt if r['parent'] == 'root')
    return 'branch' if sum(r['parent'] == trunk for r in tt) == 2 else 'linear'
seeds = sorted((int(W.split('/s')[-1]) for W in glob.glob(f'{D}/s*') if glob.glob(f'{W}/hp_map.nwk') and glob.glob(f'{W}/nohp_map.nwk')))
pick = {'linear': [], 'branch': []}
for s in seeds:
    sh = shape(f'{D}/s{s}')
    if len(pick[sh]) < 25: pick[sh].append(s)
print('linear seeds', pick['linear']); print('branch seeds', pick['branch'])
for grp in ('linear', 'branch', 'all'):
    ss = pick['linear'] + pick['branch'] if grp == 'all' else pick[grp]
    res = {s: {a: score(f'{D}/s{s}', a) for a in ('nohp', 'hp')} for s in ss}
    out = []
    for met in ('k', 'o2o', 'exact'):
        a = sum(v['nohp'][met] for v in res.values()); b = sum(v['hp'][met] for v in res.values())
        up = sum(v['hp'][met] > v['nohp'][met] for v in res.values()); dn = sum(v['hp'][met] < v['nohp'][met] for v in res.values())
        out.append(f'{met} nohp {a}/{len(ss)} hp {b}/{len(ss)} ({up}:{dn} p {p2(up, dn):.2g})')
    print(f'[{grp}] ' + ' | '.join(out))
