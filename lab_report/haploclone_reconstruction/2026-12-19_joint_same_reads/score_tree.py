"""Whole-tree score on q0-q4: same clone count AND same rooted shape (user 2026-12-18: SNV mixing does not matter). Truth shape = clones with >= 5 seen SNVs
(smaller ones contracted into their parent) or clones with any seen SNV; either is accepted, as in score.py. Arms differ only in the clustering (tree.sh).
'hponly' = HP clustering + HP ordering (tree_hp.sh). 'model' = the joint model's own tree (joint_tree.txt), extra. usage: python3 score_tree.py > summary_tree.txt"""
import csv, collections, sys
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
from eval_diplosim_haploclone import newick_parents
D = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
NINE = [24, 28, 4, 42, 10, 39, 25, 34, 60]
def shape(par):
    kids = collections.defaultdict(list)
    for c, p in par.items(): kids[p if p in par else 'ROOT'].append(c)
    f = lambda c: '(' + ''.join(sorted(f(k) for k in kids[c])) + ')'
    return f('ROOT')
NAME = {'((()()))': 'branch', '(((())))': 'line', '((()))': '2-line'}
def truth(W, m):
    tc = {r['mutation_id']: r['clone'] for r in tsv(W + '/in/truth.tsv')}; tp = {r['clone']: r['parent'] for r in tsv(W + '/in/truth_tree.tsv')}
    n = collections.Counter(tc[r['mutation_id']] for r in tsv(W + '/work/a1.tsv'))
    for c in [c for c in tp if n[c] < m]:
        for x in tp:
            if tp[x] == c: tp[x] = tp[c]
        del tp[c]
    return tp
def tree(W, a):
    if a == 'model':
        f = open(W + '/joint_tree.txt').read().split('\t'); return {str(i): p for i, p in enumerate(f[2].split(','))}
    used = {r['clone_id'] for r in tsv(f'{W}/tree/{a}.tsv')}; ip = newick_parents(open(f'{W}/tree/{a}.nwk').read())
    def up(p):
        while p in ip and p not in used: p = ip[p]
        return p
    return {c: up(p) for c, p in ip.items() if c in used}
S = [1,2,3,4,10,11,13,14,15,16,17,20,21,23,24,25,27,28,29,30,31,33,37,38,39,5,6,7,8,9,12,18,19,22,26,32,34,35,36,41,42,45,47,51,60,63,71,72,75,77]; ARMS = ('hponly', 'lastweek', 'joint', 'model'); R = {}
for q in range(5):
    for s in S:
        W = f'{D}q{q}/s{s}'; T = [truth(W, 5), truth(W, 1)]; sh = {shape(t) for t in T}; k = {len(t) for t in T}
        for a in ARMS:
            t = tree(W, a); R[a, q, s] = (len(t) in k, shape(t) in sh, NAME.get(shape(T[0]), shape(T[0])), NAME.get(shape(t), shape(t)))
for a in ARMS:
    print(a, '| K right per run', [sum(R[a, q, s][0] for s in S) for q in range(5)], '| whole tree right per run', [sum(R[a, q, s][1] for s in S) for q in range(5)],
          '| by true shape', {t: f"{sum(R[a, q, s][1] for q in range(5) for s in S if R[a, q, s][2] == t)}/{sum(R[a, q, s][2] == t for q in range(5) for s in S)}" for t in ('line', 'branch', '2-line')},
          '| right in >= 3 of 5:', sum(sum(R[a, q, s][1] for q in range(5)) >= 3 for s in S))
for x, y in (('lastweek', 'hponly'), ('joint', 'lastweek'), ('model', 'lastweek'), ('model', 'joint')):
    d = {s: sum(R[x, q, s][1] - R[y, q, s][1] for q in range(5)) for s in S}; u = sum(v > 0 for v in d.values()); v = sum(v < 0 for v in d.values()); m = u + v
    print(f'{x} vs {y}: trees better {u} worse {v} p {min(1, 2 * sum(comb(m, i) for i in range(min(u, v) + 1)) / 2 ** m):.2g}')
for a in ARMS:
    print(a, 'wrong as', dict(collections.Counter(f'{R[a, q, s][2]}->{R[a, q, s][3]}' for q in range(5) for s in S if not R[a, q, s][1]).most_common(8)))
print('nine trees, whole tree right of 5:', *ARMS)
for s in NINE: print(s, R['joint', 0, s][2], *(sum(R[a, q, s][1] for q in range(5)) for a in ARMS))
print('always the same shape: line', [sum(R['joint', q, s][2] == 'line' for s in S) for q in range(5)], 'branch', [sum(R['joint', q, s][2] == 'branch' for s in S) for q in range(5)])
