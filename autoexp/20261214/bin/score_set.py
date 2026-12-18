"""Score two arms on a seed set (adapted from autoexp/20261213b/h3/score.py). Metrics: exact (main), compat, K right, one-to-one.
arm 'base' = hpp majority of base_h1/4/5; any other name X reads X_map.tsv.
usage: python3 score_set.py <set_dir> <seed0> <armA> <armB> [settings...]
Prints per-K and all; writes per-tree tsv to <set_dir>/<setting>/scores_<armA>_<armB>.tsv"""
import sys, os, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score import score, p2
import feasible_trees as F
D, S0, A, Bm = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
SEEDS = list(range(S0, S0 + 120)); KOF = lambda s: 3 if s < S0 + 40 else 4 if s < S0 + 80 else 5
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
M = ('exact', 'compat', 'k', 'o2o')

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

def one(W, arm):
    if arm == 'base':
        b = [one(W, f'base_h{h}') for h in (1, 4, 5)]
        return {m: int(sum(x[m] for x in b) >= 2) for m in M}
    r = score(W, arm); r['compat'] = compat(W, arm); return r

have = lambda W, arm: all(os.path.exists(f'{W}/base_h{h}_map.tsv') for h in (1, 4, 5)) if arm == 'base' else os.path.exists(f'{W}/{arm}_map.tsv')

for S in (sys.argv[5:] or ['ont', 'pb']):
    ok = [s for s in SEEDS if have(f'{D}/{S}/s{s}', A) and have(f'{D}/{S}/s{s}', Bm)]
    res = {s: (one(f'{D}/{S}/s{s}', A), one(f'{D}/{S}/s{s}', Bm)) for s in ok}
    with open(f'{D}/{S}/scores_{A}_{Bm}.tsv', 'w') as f:
        f.write('seed\tK\t' + '\t'.join(f'{a}_{m}' for a in (A, Bm) for m in M) + '\n')
        for s in ok: f.write(f'{s}\t{KOF(s)}\t' + '\t'.join(str(res[s][i][m]) for i in (0, 1) for m in M) + '\n')
    print(f'== {S}: trees {len(ok)}/120  ({A} -> {Bm})')
    for K in (3, 4, 5, 'all'):
        ss = [s for s in ok if K == 'all' or KOF(s) == K]; line = f'  K={K} n={len(ss)}'
        for m in M:
            a = sum(res[s][0][m] for s in ss); b = sum(res[s][1][m] for s in ss)
            up = sum(res[s][1][m] > res[s][0][m] for s in ss); dn = sum(res[s][1][m] < res[s][0][m] for s in ss)
            line += f' | {m} {a}->{b} ({up}:{dn} p {p2(up, dn):.2g})'
        print(line)
