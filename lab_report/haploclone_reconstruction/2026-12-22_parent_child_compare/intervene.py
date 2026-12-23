"""Step 2: change only the linkage of one parent-child SNV pair, re-run the frozen joint clustering, read the cluster count. usage: python3 intervene.py > intervene.txt
tree 4: drop = that pair's row removed (its reads go back to the VAF term); no10 = its 10 reads become 11 (child SNV gains the same number of alt reads).
tree 28: add_k = one pair row added between a parent and a child SNV of the same HP, 9 spanning reads, k of them 10; per-SNV ref / alt counts unchanged. 3 SNV pairs per draw (first child SNVs, by id, that allow every k)."""
import csv, os, shutil, subprocess, sys, collections
from concurrent.futures import ThreadPoolExecutor
import lib
OUT = lib.DATA + '/intervene'; S = 9
def copy(W, V):
    os.makedirs(V + '/in', exist_ok=True); os.makedirs(V + '/work', exist_ok=True)
    for f in ('data_hp.tsv', 'pairs.tsv', 'truth.tsv', 'truth_tree.tsv'): shutil.copy(f'{W}/in/{f}', f'{V}/in/{f}')
def write(p, rows):
    w = csv.DictWriter(open(p, 'w'), rows[0].keys(), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
jobs = []
for q in range(5):
    W = f'{lib.OLD}/q{q}/s4'; (i, j, v), = lib.cross(W, '5', '3')
    V = f'{OUT}/t4_same/q{q}'; copy(W, V); jobs.append(('t4_same', q, 0, V, v))
    V = f'{OUT}/t4_drop/q{q}'; copy(W, V); P = [r for r in lib.tsv(W + '/in/pairs.tsv') if {r['mutation_i'], r['mutation_j']} != {i, j}]; write(V + '/in/pairs.tsv', P); jobs.append(('t4_drop', q, 0, V, v))
    V = f'{OUT}/t4_no10/q{q}'; copy(W, V); P = lib.tsv(W + '/in/pairs.tsv'); k = v[1]
    for r in P:
        if {r['mutation_i'], r['mutation_j']} == {i, j}: r.update(n11=v[0] + k, n10=0, n01=0)
    D = lib.tsv(W + '/in/data_hp.tsv')
    for r in D:
        if r['mutation_id'] == j: h = r['snv_hp'][-1]; r[f'alt_hp{h}'] = int(r[f'alt_hp{h}']) + k; r[f'ref_hp{h}'] = int(r[f'ref_hp{h}']) - k
    write(V + '/in/pairs.tsv', P); write(V + '/in/data_hp.tsv', D); jobs.append(('t4_no10', q, 0, V, v))
    W = f'{lib.OLD}/q{q}/s28'; assert not lib.cross(W, '5', '1'); V = f'{OUT}/t28_same/q{q}'; copy(W, V); jobs.append(('t28_same', q, 0, V, None))
    tc = {r['mutation_id']: r['clone'] for r in lib.tsv(W + '/in/truth.tsv')}; inpair = {m for r in lib.tsv(W + '/in/pairs.tsv') for m in (r['mutation_i'], r['mutation_j'])}
    D = [r for r in lib.tsv(W + '/in/data_hp.tsv') if r['mutation_id'] not in inpair]; cnt = lambda r: (int(r['alt_hp' + r['snv_hp'][-1]]), int(r['ref_hp' + r['snv_hp'][-1]]))
    fits = lambda r, lo, hi: cnt(r)[0] >= hi and cnt(r)[1] >= S - lo   # enough alt and ref reads for every k = 0..3
    ch = [r for r in D if tc[r['mutation_id']] == '1' and fits(r, 1, 4)]; pa = [r for r in D if tc[r['mutation_id']] == '5' and fits(r, 4, 4)]; used = set(); n = 0
    for c in ch:
        p = next((r for r in pa if r['snv_hp'] == c['snv_hp'] and r['mutation_id'] not in used), None)
        if p is None or n == 3: continue
        used.add(p['mutation_id'])
        for k in range(4):   # parent alt on 4 of 9 spanning reads (as expected at CCF 0.573 -> 5, 0.4926 -> 4), k of them without the child mutation
            V = f'{OUT}/t28_add{k}/q{q}_{n}'; copy(W, V); P = lib.tsv(W + '/in/pairs.tsv'); P.append(dict(P[0], mutation_i=p['mutation_id'], mutation_j=c['mutation_id'], hap=c['snv_hp'], n11=4 - k, n10=k, n01=0, n00=S - 4)); write(V + '/in/pairs.tsv', P)
            jobs.append((f't28_add{k}', q, n, V, (p['mutation_id'], cnt(p), c['mutation_id'], cnt(c))))
        n += 1
    print('draw', q, 'tree 28 pairs placed', n, file=sys.stderr)
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
def run(x):
    V = x[3]
    if not os.path.exists(V + '/kpath_joint.tsv'): subprocess.run(['python3', lib.J + '/joint_clean.py', V], env=env, stdout=open(V + '/work/joint.log', 'w'), stderr=subprocess.STDOUT)
    if not os.path.exists(V + '/kpath_joint.tsv'): return x, None, None
    r = [l.rstrip('\n').split('\t') for l in open(V + '/kpath_joint.tsv')]; return x, lib.K_of(V + '/kpath_joint.tsv'), next(((f[1], f[3], f[7]) for f in r if f[0] == '2'), None)
with ThreadPoolExecutor(30) as ex: R = list(ex.map(run, jobs))
T = collections.defaultdict(list)
for (a, q, n, V, v), K, f in R: T[a].append(K); print(a, f'draw {q} rep {n}', 'K', K, '2->3 LR/p/fit', f, v)
print(); [print(a, 'K>=3:', sum((k or 0) >= 3 for k in T[a]), '/', len(T[a]), 'missing', T[a].count(None), T[a]) for a in sorted(T)]
