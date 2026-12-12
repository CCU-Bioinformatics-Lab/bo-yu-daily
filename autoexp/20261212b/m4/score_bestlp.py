"""Per tree, pick the haploclone seed among (1,3,4,5) whose run reached the highest log_p (no truth used) and score it; hpp vs pa.
Also counts how often each seed is stuck (its max log_p > 5 below the best seed). usage: python3 m4/score_bestlp.py > m4/score_bestlp.txt"""
import sys, os, csv, collections
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
import score as S
from score_arm import L, B
D = '/bip8_disk/boyu114/autoexp_20261212b_data'; R = '/bip8_disk/boyu114/main_work/autoexp/20261212b'
rd = lambda f: open(f'{R}/hold/{f}').read().split()
SEEDS = (1, 3, 4, 5)
def maxlp(O):
    m = None
    with open(f'{O}/run/iterations.tsv') as f:
        r = csv.reader(f, delimiter='\t'); h = next(r); i = h.index('log_p')
        for row in r:
            v = float(row[i]); m = v if m is None or v > m else m
    return m
def sign(up, dn):
    n = up + dn; k = min(up, dn); return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
for name, base, ss in (('tune c100d25', f'{D}/g1/c100d25', L + B), ('holdout 1', f'{D}/hold/c100d25', rd('lin.txt') + rd('br.txt')),
                       ('holdout 2', f'{D}/hold2/c100d25', rd('lin2.txt') + rd('br2.txt'))):
    res = {}; stuck = collections.Counter()
    for a in ('hpp', 'pa'):
        res[a] = {}
        for s in ss:
            lp = {h: maxlp(f'{base}/s{s}/{a}/h{h}') for h in SEEDS}; hb = max(lp, key=lp.get)
            for h in SEEDS: stuck[(a, h)] += lp[hb] - lp[h] > 5
            res[a][s] = S.score(f'{base}/s{s}/sc_{a}_h{hb}', 'x')['exact']
    up = sum(res['pa'][s] > res['hpp'][s] for s in ss); dn = sum(res['pa'][s] < res['hpp'][s] for s in ss)
    print(f"{name:12} best-logp exact hpp {sum(res['hpp'].values())} pa {sum(res['pa'].values())} /{len(ss)}  {up}:{dn} p {sign(up, dn):.2g} | stuck runs (>5 log_p below best): " + ' '.join(f'{a}-h{h} {stuck[(a, h)]}' for a in ('hpp', 'pa') for h in SEEDS))
