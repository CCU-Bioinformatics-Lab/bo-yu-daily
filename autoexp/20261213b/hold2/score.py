"""Holdout scoring (PROTOCOL append): scratch vs baseline hpp (majority of seeds 1/4/5) per setting and per K.
Metrics: exact (main), K right, one-to-one, compatible-set (user 12-08 rule; feasible_trees.py). usage: python3 score.py [settings...]"""
import sys, os, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
import feasible_trees as F
D = '/bip8_disk/boyu114/autoexp_20261213b_data/hold2'
SEEDS = list([s for s in range(4001, 4121) if s != 4072]); KOF = lambda s: 3 if s <= 4040 else 4 if s <= 4080 else 5
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))

def compat(W, arm):
    tp = {r['clone']: r['parent'] for r in tsv(f'{W}/in/truth_tree.tsv')}
    troot = [c for c in tp if tp[c] == 'root'][0]; tpar = {c: p for c, p in tp.items() if p != 'root'}
    rows = tsv(f'{W}/{arm}_map.tsv'); cl = f'{W}/work/cl_{arm}.tsv'
    with open(cl, 'w') as f:
        f.write('mutation_id\tcluster_id\n'); [f.write(f"{r['mutation_id']}\t{r['clone_id']}\n") for r in rows]
    cc = F.ccfs(f'{W}/in/data_hp.tsv', cl)
    if len(cc) != len(tp): return 0
    root = max(cc, key=lambda c: cc[c][0])
    return int(F.shape(tpar, troot) in {F.shape(p, root) for p in F.feasible(cc)})

def arm_scores(W, arm):
    r = score(W, arm); r['compat'] = compat(W, arm); return r

for S in (sys.argv[1:] or ['L36', 'L36e']):
    ok = [s for s in SEEDS if os.path.exists(f'{D}/{S}/s{s}/sc4_map.nwk') and all(os.path.exists(f'{D}/{S}/s{s}/base_h{h}_map.nwk') for h in (1, 4, 5))]
    res = {}
    for s in ok:
        W = f'{D}/{S}/s{s}'
        b = [arm_scores(W, f'base_h{h}') for h in (1, 4, 5)]
        res[s] = {'base': {m: int(sum(x[m] for x in b) >= 2) for m in ('k', 'o2o', 'exact', 'compat')}, 'sc': arm_scores(W, 'sc4')}
    print(f'== {S}: trees {len(ok)}/119')
    for K in (3, 4, 5, 'all'):
        ss = [s for s in ok if K == 'all' or KOF(s) == K]
        line = f'  K={K} n={len(ss)}'
        for m in ('exact', 'compat', 'k', 'o2o'):
            b = sum(res[s]['base'][m] for s in ss); c = sum(res[s]['sc'][m] for s in ss)
            up = sum(res[s]['sc'][m] > res[s]['base'][m] for s in ss); dn = sum(res[s]['sc'][m] < res[s]['base'][m] for s in ss)
            line += f' | {m} base {b} sc {c} ({up}:{dn} p {p2(up, dn):.2g})'
        print(line)
