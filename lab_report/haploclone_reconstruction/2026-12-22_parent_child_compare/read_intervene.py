"""usage: python3 read_intervene.py > intervene.txt"""
import collections, glob, os
import lib, lib2
D = lib.DATA + '/intervene/'; N = {}
for a in ('t4_same', 't4_drop', 't4_no10', 't28_same', 't28_add0', 't28_add1', 't28_add2', 't28_add3'):
    print('==', a); ks = []
    for W in sorted(glob.glob(D + a + '/q*')):
        f = lib2.fit(W); X = lib.cross_raw(W, '5', '3' if a[:3] == 't4_' else '1')
        if f is None: print(os.path.basename(W), 'MISSING'); ks.append(None); continue
        ks.append(f['K']); print(os.path.basename(W), 'K', f['K'], 'LR 2->3', f['LR'], 'p', f['p'], 'CCF', f['ccf'], 'sizes', f['size'], 'parent-child pairs', X)
    N[a] = ks
print()
for a, k in N.items(): print(a, 'K >= 3:', sum((x or 0) >= 3 for x in k), '/', len(k), k)
