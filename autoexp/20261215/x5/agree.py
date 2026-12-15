"""X5 (new mechanism probe, adjacent problem: knowing WHEN a tree is right). For each tree, do two arms give the same tree
(same nwk topology after canonical relabel by CCF order and the same SNV partition up to label)? Report exact rate of arm B
when the arms agree vs disagree. usage: python3 agree.py <set_dir> <seed0> <n> <armA> <armB>"""
import sys, os, csv
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261214/bin')
from score import score
D, S0, N, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
def part(W, a):
    g = {}
    for r in csv.DictReader(open(f'{W}/{a}_map.tsv'), delimiter='\t'): g.setdefault(r['clone_id'], set()).add(r['mutation_id'])
    return {frozenset(v) for v in g.values()}
def jacc_match(p, q):  # same partition up to <= 2% of SNVs
    if len(p) != len(q): return False
    tot = sum(len(x) for x in p); miss = 0
    for x in p: miss += len(x) - max(len(x & y) for y in q)
    return miss <= 0.02 * tot
res = {'agree': [0, 0], 'disagree': [0, 0]}
for s in range(S0, S0 + N):
    W = f'{D}/s{s}'
    if not (os.path.exists(f'{W}/{A}_map.tsv') and os.path.exists(f'{W}/{B}_map.tsv')): continue
    same = jacc_match(part(W, A), part(W, B)) and open(f'{W}/{A}_map.nwk').read().count('(') == open(f'{W}/{B}_map.nwk').read().count('(')
    k = 'agree' if same else 'disagree'; res[k][0] += 1; res[k][1] += score(W, B)['exact']
for k, (n, e) in res.items(): print(f'{os.path.basename(D)} {A} vs {B}: {k:8s} n {n:3d} exact({B}) {e} ({e / max(n, 1):.2f})')
