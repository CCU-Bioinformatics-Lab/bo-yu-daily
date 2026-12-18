"""Outer-1 probe A: true K, truth-started EM fit (fitted c, w), size-preserving labels with FITTED sizes round(sum R) -> arm orcfitsz.
D1c (critique check): true params, ONE E-step, labels by size-preserving assignment with the TRUE cluster sizes (orcsz).
D1b oracle arm (writes W/orc_map.tsv/.nwk): truth-started SC7 EM (true labels, true tree), labels = argmax of the
exact node posterior (VAF + pairs), true tree. = ceiling of exact under SC7's model with truth as the start.
Also orcfix: posterior at TRUE ccf and weights without refitting (no EM), written as orcfix_map.
Based on D1 oracle: is SC7's failure a search failure or a scoring (information) failure?
For one tree W: F_sc7 = SC7 objective (exact marginal log-lik, frozen sc7.py functions) at SC7's own (labels, tree) refit by EM;
F_truth = same objective started from the true labels and true tree; F_truthlab_sc7tree / F_sc7lab_truetree when K matches.
usage: SC7_E=<E> python3 oracle.py <W> <eps>   prints one tsv line"""
import sys, os, csv, runpy, re
import numpy as np
W, eps = sys.argv[1], float(sys.argv[2])
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
g = runpy.run_path('/bip8_disk/boyu114/main_work/autoexp/20261213b/r3/sc7.py', run_name='sc7mod')
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def load(W):  # = sc7_na.py load (NA snv_hp -> HP1)
    rows = tsv(f'{W}/in/data_hp.tsv')
    ids = [r['mutation_id'] for r in rows]
    h = [r['snv_hp'][-1] if r['snv_hp'] != 'NA' else '1' for r in rows]
    a = np.array([int(r[f'alt_hp{x}']) for r, x in zip(rows, h)], float)
    n = a + np.array([int(r[f'ref_hp{x}']) for r, x in zip(rows, h)], float)
    idx = {m: i for i, m in enumerate(ids)}; pairs = []
    for r in tsv(f'{W}/in/pairs.tsv'):
        i, j = idx.get(r['mutation_i']), idx.get(r['mutation_j'])
        if i is None or j is None: continue
        pairs.append((i, j, int(r['n11']), int(r['n10']), int(r['n01']), int(r['n00'])))
    return ids, a, n, pairs
ids, a, n, pairs = load(W)
P = np.array(pairs, float).reshape(-1, 6)
st = g['Struct'](len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = g['Data'](a, n, P[:, 2:], st)
idx = {m: i for i, m in enumerate(ids)}

def parse_nwk(s):  # '((1,2)0)root;' -> parent dict child->parent (root clone -> None)
    s = s.strip().rstrip(';'); par = {}; stack = []; i = 0; last = None
    tok = re.findall(r'\(|\)|,|[^(),]+', s)
    nodes = []  # stack of child lists
    for t in tok:
        if t == '(': nodes.append([])
        elif t == ',': pass
        elif t == ')': kids = nodes.pop(); last = ('close', kids)
        else:
            if last and last[0] == 'close':
                for k in last[1]: par[k] = t
                last = None
            else: pass
            if nodes: nodes[-1].append(t)
    return par

def to_par(parent, labels):  # parent: clone->parent clone (root clone has parent None/'root'); returns par list with trunk = 0
    clones = sorted(set(labels.values()) | set(parent.keys()) - {'root'}, key=str)
    root = [c for c in clones if parent.get(c) in (None, 'root')]
    order = root + [c for c in clones if c not in root]
    pos = {c: i for i, c in enumerate(order)}
    par = [-1 if parent.get(c) in (None, 'root') else pos[parent[c]] for c in order]
    z = np.array([pos[labels[m]] for m in ids]); return par, z

# truth
tt = {r['clone']: r['parent'] for r in tsv(f'{W}/in/truth_tree.tsv')}
tl = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv') if r['mutation_id'] in idx}
tl = {m: tl[m] for m in ids}
used = set(tl.values()); tt = {c: p for c, p in tt.items() if c in used or any(tt.get(x) == c for x in used)}
par_t, z_t = to_par(tt, tl)
# sc7
sl = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/sc7_map.tsv')}
sp = parse_nwk(open(f'{W}/sc7_map.nwk').read()); sp = {c: (None if p == 'root' else p) for c, p in sp.items()}
par_s, z_s = to_par(sp, sl)
if par_s[0] != -1 or sum(p == -1 for p in par_s) != 1: print('PARSE_FAIL', W); sys.exit()
em = g['em']
ft = em(d, par_t, eps, z0=z_t)
K = len(par_t)
def write(arm, z, par, c):
    used = [k for k in range(K) if (z == k).any() or k == 0]
    def up(k):
        while k not in used: k = par[k]
        return k
    newpar = [-1 if k == 0 else used.index(up(par[k])) for k in used]
    zz = np.array([used.index(x) for x in z]); KK = len(used)
    with open(f'{W}/{arm}_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tccf\n')
        for m, k in zip(ids, zz): f.write(f'{m}\t{k}\t{c[used[k]]:.4f}\n')
    def nw(k):
        kids = [x for x in range(KK) if newpar[x] == k]
        return (f"({','.join(nw(x) for x in kids)}){k}" if kids else str(k))
    open(f'{W}/{arm}_map.nwk', 'w').write(f'({nw(0)})root;\n')
# fixed truth params: one E-step only (iters=0 not supported -> use iters=1 from true c, w)
order_c = {}
tcc = {r['clone']: float(r['true_ccf']) for r in tsv(f'{W}/in/truth_tree.tsv')}
clones = sorted(set(tl.values()) | set(tt.keys()) - {'root'}, key=str)
root = [c for c in clones if tt.get(c) in (None, 'root')]; order = root + [c for c in clones if c not in root]
c_true = np.array([tcc[c] for c in order]); w_true = np.array([max((z_t == k).mean(), 1e-6) for k in range(K)])
c_true[0] = 1.0
from scipy.optimize import linear_sum_assignment
def sizelab(R, n):
    slots = np.repeat(np.arange(len(n)), n)
    C = -np.log(np.clip(R, 1e-300, None))[:, slots]
    _, col = linear_sum_assignment(C); return slots[col]
m = ft.R.sum(0); nf = np.floor(m).astype(int); nf[np.argsort(-(m - nf))[:len(ids) - nf.sum()]] += 1
write('orcfitsz', sizelab(ft.R, nf), par_t, ft.c)
print(os.path.basename(W), K, f'{ft.F:.2f}', f'{fx.F:.2f}')
