"""User's compatible-set score (memory scoring-compatible-set; autoexp/20261208/feasible_trees.py) with artefacts present:
correct = inferred clone count == true clone count (artefact-majority clones count) AND the true shape is among the shapes
compatible with the arm's cluster CCFs (sum rule, 2 SE). Majority over haploclone seeds 1 4 5.
usage: python3 compat_noise.py SETDIR [SETDIR...]   (arm hpp)"""
import sys, os, csv, glob
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208')
import feasible_trees as F
from math import comb
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def one(W, mapf, tmp):
    tp = {r['clone']: r['parent'] for r in tsv(f'{W}/in/truth_tree.tsv')}
    troot = [c for c in tp if tp[c] == 'root'][0]; tpar = {c: p for c, p in tp.items() if p != 'root'}
    rows = [r for r in tsv(mapf) if int(r['clone_id']) >= 0]
    with open(tmp, 'w') as f:
        f.write('mutation_id\tcluster_id\n'); [f.write(f"{r['mutation_id']}\t{r['clone_id']}\n") for r in rows]
    cc = F.ccfs(f'{W}/in/data_hp.tsv', tmp)
    if len(cc) != len(tp): return 0
    root = max(cc, key=lambda c: cc[c][0])
    return int(F.shape(tpar, troot) in {F.shape(p, root) for p in F.feasible(cc)})
def arm(S):
    out = {}
    for W in glob.glob(f'{S}/p*/s*'):
        ms = [f'{W}/hpp/h{h}/map.tsv' for h in (1, 4, 5)]
        if not all(os.path.exists(m) for m in ms): continue
        v = [one(W, m, f'{os.path.dirname(m)}/.cl.tsv') for m in ms]
        out['/'.join(W.split('/')[-2:])] = int(sum(v) * 2 > 3)
    return out
if __name__ == '__main__':
    base = None
    for S in sys.argv[1:]:
        R = arm(S); line = f'{S.split("/")[-2]}/{S.split("/")[-1]}: compatible {sum(R.values())}/{len(R)}'
        if base is not None:
            ks = base.keys() & R.keys(); b = sum(R[k] > base[k] for k in ks); c = sum(R[k] < base[k] for k in ks)
            n = b + c; p = 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(min(b, c) + 1)) / 2 ** n)
            line += f'  vs first {b}:{c} p {p:.3g}'
        else: base = R
        print(line)
