"""User's 12-08 scoring (memory scoring-compatible-set; autoexp/20261208/feasible_trees.py): correct = clone count right AND the true
tree shape is in the set of shapes compatible with the data (sum rule with 2 SE on the arm's own cluster CCFs). Also mean set size
(number of compatible labelled trees). Majority over seeds for haploclone arms. usage: python3 compat.py > compat.txt"""
import sys, os, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208')
import feasible_trees as F
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
from score_arm import L, B
D = '/bip8_disk/boyu114/autoexp_20261212b_data'; R = '/bip8_disk/boyu114/main_work/autoexp/20261212b'
rd = lambda f: open(f'{R}/hold/{f}').read().split()
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def one(W, mapf):
    tt = tsv(f'{W}/in/truth_tree.tsv'); tp = {r['clone']: r['parent'] for r in tt}
    troot = [c for c in tp if tp[c] == 'root'][0]; tpar = {c: p for c, p in tp.items() if p != 'root'}
    rows = tsv(mapf); cl = f'{W}/.cl_{abs(hash(mapf))}.tsv'
    with open(cl, 'w') as f:
        f.write('mutation_id\tcluster_id\n'); [f.write(f"{r['mutation_id']}\t{r['clone_id']}\n") for r in rows]
    cc = F.ccfs(f'{W}/in/data_hp.tsv', cl)
    if len(cc) != len(tp): return 0, 0
    root = max(cc, key=lambda c: cc[c][0]); fe = F.feasible(cc)
    return int(F.shape(tpar, troot) in {F.shape(p, root) for p in fe}), len(fe)
def arm(W, a, seeds):
    if a in ('ours', 'm7f'): return one(W, f'{W}/{a}/x_map.tsv')
    v = [one(W, f'{W}/{a}/h{h}/map.tsv') for h in seeds]
    return int(sum(x[0] for x in v) * 2 > len(v)), sum(x[1] for x in v) / len(v)
SETS = [('tune c20d5', f'{D}/g1/c20d5', L + B, ['hpp', 'pa', 'orp', 'ours']),
        ('holdout c20d5', f'{D}/holdc20', rd('lin.txt') + rd('br.txt') + rd('lin2.txt') + rd('br2.txt'), ['hpp', 'ours']),
        ('tune c100d25', f'{D}/g1/c100d25', L + B, ['hpp', 'pa', 'ours']),
        ('hold1+2 c100d25', None, None, ['hpp', 'pa', 'ours'])]
for name, base, ss, arms in SETS:
    if base is None:
        items = [(f'{D}/hold/c100d25/s{s}') for s in rd('lin.txt') + rd('br.txt')] + [(f'{D}/hold2/c100d25/s{s}') for s in rd('lin2.txt') + rd('br2.txt')]
    else:
        items = [f'{base}/s{s}' for s in ss]
    out = []
    for a in arms:
        r = [arm(W, a, (1, 4, 5)) for W in items]
        out.append(f'{a} {sum(x[0] for x in r)}/{len(r)} (set size {sum(x[1] for x in r) / len(r):.2f})')
    print(f'{name:16}', ' | '.join(out))
