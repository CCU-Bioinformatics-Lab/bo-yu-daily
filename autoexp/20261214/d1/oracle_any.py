"""D1 oracle for any arm (env ARM, default sc7). D1 oracle: is SC7's failure a search failure or a scoring (information) failure?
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
sl = {r['mutation_id']: r['clone_id'] for r in tsv(f"{W}/{os.environ.get('ARM', 'sc7')}_map.tsv")}
sp = parse_nwk(open(f"{W}/{os.environ.get('ARM', 'sc7')}_map.nwk").read()); sp = {c: (None if p == 'root' else p) for c, p in sp.items()}
par_s, z_s = to_par(sp, sl)
if par_s[0] != -1 or sum(p == -1 for p in par_s) != 1: print('PARSE_FAIL', W); sys.exit()
em = g['em']
Fs = em(d, par_s, eps, z0=z_s).F
Ft = em(d, par_t, eps, z0=z_t).F
Kt, Ks = len(par_t), len(par_s)
x1 = x2 = float('nan')
if Kt == Ks:
    x1 = em(d, par_s, eps, z0=z_t).F   # true labels, sc7 tree
    x2 = em(d, par_t, eps, z0=z_s).F   # sc7 labels (index-matched as-is), true tree: only meaningful if labels align
print(f'{os.path.basename(W)}\t{Kt}\t{Ks}\t{Ft:.2f}\t{Fs:.2f}\t{Ft-Fs:.2f}\t{x1:.2f}')
