"""R1: score the from-scratch method (ours, deterministic) against haploclone arms (majority over given seeds).
Shapes from each tree's own truth. usage: python3 restart/score_val.py > restart/score_val.txt"""
import sys, os, csv
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
from gscore import gscore
from score_arm import L, B
D = '/bip8_disk/boyu114/autoexp_20261212b_data'; R = '/bip8_disk/boyu114/main_work/autoexp/20261212b'
rd = lambda f: open(f'{R}/hold/{f}').read().split()
def shape(W):
    p = [r['parent'] for r in csv.DictReader(open(f'{W}/in/truth_tree.tsv'), delimiter='\t') if r['parent'] != 'root']
    return 'br' if len(p) != len(set(p)) else 'lin'
def link(W, a, h):
    d = f'{W}/sc_{a}_h{h}'; O = f'{W}/{a}/h{h}'; os.makedirs(d, exist_ok=True)
    for x, y in (('in', f'{W}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
        if not os.path.lexists(f'{d}/{x}'): os.symlink(y, f'{d}/{x}')
    return d
def arm(W, a, seeds, m):
    if a == 'ours':
        d = f'{W}/sc_ours'; os.makedirs(d, exist_ok=True)
        for x, y in (('in', f'{W}/in'), ('x_map.tsv', f'{W}/ours/x_map.tsv'), ('x_map.nwk', f'{W}/ours/x_map.nwk')):
            if not os.path.lexists(f'{d}/{x}'): os.symlink(y, f'{d}/{x}')
        v = [S.score(d, 'x')[m] if m != 'g' else gscore(d, 'x')['gexact']]
    else:
        v = [(S.score(link(W, a, h), 'x')[m] if m != 'g' else gscore(link(W, a, h), 'x')['gexact']) for h in seeds]
    return int(sum(v) * 2 > len(v))
def sign(u, d):
    n = u + d; k = min(u, d); return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
SETS = [('tune c20d5', f'{D}/g1/c20d5', L + B, ['hpp', 'pa'], (1, 4, 5)),
        ('holdout c20d5 (150)', f'{D}/holdc20', rd('lin.txt') + rd('br.txt') + rd('lin2.txt') + rd('br2.txt'), ['hpp'], (1, 4, 5)),
        ('tune c100d25', f'{D}/g1/c100d25', L + B, ['hpp', 'pa'], (1, 4, 5)),
        ('hold1 c100d25', f'{D}/hold/c100d25', rd('lin.txt') + rd('br.txt'), ['hpp', 'pa'], (1, 4, 5)),
        ('hold2 c100d25', f'{D}/hold2/c100d25', rd('lin2.txt') + rd('br2.txt'), ['hpp', 'pa'], (1, 4, 5)),
        ('tune c100d25c (callable)', f'{D}/g1/c100d25c', L + B, ['hpp', 'pa'], (1, 2, 3))]
for name, base, ss, arms, seeds in SETS:
    sh = {s: shape(f'{base}/s{s}') for s in ss}
    for m in ('exact', 'g'):
        res = {a: {s: arm(f'{base}/s{s}', a, seeds, m) for s in ss} for a in ['ours'] + arms}
        line = f'{name:26} {m:5} ' + ' '.join(f"{a} {sum(res[a].values())} (lin {sum(res[a][s] for s in ss if sh[s]=='lin')} br {sum(res[a][s] for s in ss if sh[s]=='br')})" for a in res)
        for a in arms:
            u = sum(res['ours'][s] > res[a][s] for s in ss); d = sum(res['ours'][s] < res[a][s] for s in ss)
            line += f' | ours vs {a} {u}:{d} p {sign(u, d):.2g}'
        print(line + f' /{len(ss)}')
