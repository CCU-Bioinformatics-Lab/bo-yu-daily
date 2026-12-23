"""Step 3 read-out. usage: python3 read_factorial.py > factorial.txt"""
import collections, glob, os
from scipy.stats import fisher_exact
import lib, lib2
C = ('ccf4_n4', 'ccf4_n28', 'ccf28_n4', 'ccf28_n28'); R = []; miss = collections.Counter()
for c in C:
    for W in sorted(glob.glob(f'{lib.DATA}/{c}/s*')):
        f = lib2.fit(W)
        if f is None: miss[c] += 1; continue
        X = lib.cross_raw(W, '2', '3'); p, k = (0.4699, 0.3787) if c.startswith('ccf4') else (0.573, 0.4926); ok, sh = lib2.tree_ok(W); py = W + '/kpath_joint.tsv'
        near = f['K'] == 3 and any(abs(a - p) <= .05 and abs(b - k) <= .05 for i, a in enumerate(f['ccf']) for j, b in enumerate(f['ccf']) if i != j)
        R.append(dict(cell=c, s=os.path.basename(W), K=f['K'], LR=f['LR'], p=f['p'], ccf=f['ccf'], size=f['size'], pairs=len(X), span=sum(sum(x[2]) for x in X), ten=sum(x[2][1] for x in X), one=sum(x[2][2] for x in X), tree=ok, shape=sh, near=near, py=lib.K_of(py) if os.path.exists(py) else None))
print('missing', dict(miss)); q = [r for r in R if r['py']]; print('Python against Rust cluster count, same in', sum(r['py'] == r['K'] for r in q), '/', len(q))
print('01 reads between parent and child (must be 0):', sum(r['one'] for r in R)); f = lambda v, k: f"{sum(1 for r in v if k(r))}/{len(v)}"
print('cell | K=3 | whole tree right | K=3 with both CCFs within 0.05 | K counts | trees with >= 1 parent-child pair | with >= 1 ten read | >= 2 | mean pairs | 10 reads / spanning')
for c in C:
    v = [r for r in R if r['cell'] == c]
    if v: print(c, '|', f(v, lambda r: r['K'] == 3), '|', f(v, lambda r: r['tree']), '|', f(v, lambda r: r['near']), '|', dict(collections.Counter(r['K'] for r in v)), '|', f(v, lambda r: r['pairs'] > 0), '|', f(v, lambda r: r['ten'] > 0), '|', f(v, lambda r: r['ten'] > 1), '|', round(sum(r['pairs'] for r in v) / len(v), 2), '|', sum(r['ten'] for r in v), '/', sum(r['span'] for r in v))
def test(name, a, b, k):
    x = [sum(k(r) for r in R if r['cell'] in g) for g in (a, b)]; n = [sum(r['cell'] in g for r in R) for g in (a, b)]; print(name, f'{x[0]}/{n[0]} vs {x[1]}/{n[1]}', 'Fisher p %.2g' % fisher_exact([[x[0], n[0] - x[0]], [x[1], n[1] - x[1]]])[1])
for nm, k in (('K=3', lambda r: r['K'] == 3), ('whole tree', lambda r: r['tree'])):
    test(nm + ' | SNV numbers of tree 4 vs tree 28:', ('ccf4_n4', 'ccf28_n4'), ('ccf4_n28', 'ccf28_n28'), k); test(nm + ' | CCFs of tree 4 vs tree 28:', ('ccf4_n4', 'ccf4_n28'), ('ccf28_n4', 'ccf28_n28'), k)
print('K=3 by number of 10 reads (parent mutation without child mutation):')
for t, g in (('0, no pair', lambda r: r['pairs'] == 0), ('0, pair present', lambda r: r['pairs'] > 0 and r['ten'] == 0), ('1', lambda r: r['ten'] == 1), ('2', lambda r: r['ten'] == 2), ('>=3', lambda r: r['ten'] >= 3)):
    print('  ', t, '| all', f([r for r in R if g(r)], lambda r: r['K'] == 3), '|', ' '.join(f"{c} {f([r for r in R if g(r) and r['cell'] == c], lambda r: r['K'] == 3)}" for c in C))
print(); [print(r) for r in R]
