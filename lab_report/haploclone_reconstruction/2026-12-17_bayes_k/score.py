"""Score result.tsv: cluster count right / under / over (truth K = 3), plus haploclone's current pre-clustering (k0, alpha 0.05).
usage: python3 score.py > summary.txt"""
import csv, collections
from math import comb
F = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/ktest/'
rows = [l.rstrip('\n').split('\t') for l in open('result.tsv') if l.strip()]
K = {}
for r in rows:
    s = int(r[0]); cur = len({x['cluster_id'] for x in csv.DictReader(open(f'{F}s{s}/run_k0.precluster.tsv'), delimiter='\t')})
    K[s] = dict(cur=cur, fixed=int(r[1]), bayes=int(r[2]), oracle=int(r[3]), lr=float(r[4]), ccf=r[5], size=r[6])
def tally(arm):
    c = collections.Counter('right' if v[arm] == 3 else 'under' if v[arm] < 3 else 'over' for v in K.values()); return c
def mcnemar(x, y):
    b = [s for s in K if K[s][x] == 3 and K[s][y] != 3]; c = [s for s in K if K[s][y] == 3 and K[s][x] != 3]
    m = len(b) + len(c); k = min(len(b), len(c))
    p = min(1.0, 2 * sum(comb(m, i) for i in range(k + 1)) / 2 ** m) if m else 1.0
    return f'{x} vs {y}: {len(b)}:{len(c)} p {p:.3g}  {sorted(b)} / {sorted(c)}'
print(f'trees {len(K)} (truth K = 3 for all)')
for arm, name in (('cur', 'haploclone now (alpha 0.05, 40 boot)'), ('fixed', 'fixed alpha 0.05 (this script)'),
                  ('bayes', 'Bayes decision (data-dependent cut)'), ('oracle', 'oracle: true params, 2 vs 3')):
    t = tally(arm); print(f'{name:40s} right {t["right"]:2d} | under {t["under"]:2d} | over {t["over"]:2d}')
for x, y in (('bayes', 'cur'), ('bayes', 'fixed'), ('oracle', 'bayes')): print(mcnemar(x, y))
print('--- trees not right in some arm: seed cur fixed bayes oracle | oracle 2dLL | CCF | sizes')
for s in sorted(K):
    v = K[s]
    if 3 not in (v['cur'],) or v['bayes'] != 3 or v['fixed'] != 3 or v['oracle'] != 3:
        print(f"s{s}\t{v['cur']} {v['fixed']} {v['bayes']} {v['oracle']}\t{v['lr']:.1f}\t{v['ccf']}\t{v['size']}")
