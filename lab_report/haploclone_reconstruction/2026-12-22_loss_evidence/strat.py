"""usage: python3 strat.py test > strat.txt   by CCF gap; how SNVs of the two close clones are placed in the right trees; which clusters are the extra ones of the controls"""
import collections, sys
from score import table, D, s
S = sys.argv[1]; X = {x['seed']: x for x in s.tsv(f'{S}.tsv')}; gap = lambda x: float(X[x]['ccf_a']) - float(X[x]['ccf_b'])
for c, r in (('L30', '0 1'), ('L10', '0'), ('N0', '0')):
    for a in ('l2_oa', 'l2_la'):
        v = {k: q for k, q in table(S, ['hg8r'], [c], [a], r.split())['hg8r', c, a].items() if q}
        if v: print(c, a, *(f"gap {n}: right {sum(q['right'] for k, q in v.items() if f(gap(k[0])))}/{sum(f(gap(k[0])) for k in v)}, tree {sum(q['tree'] for k, q in v.items() if f(gap(k[0])))}" for n, f in (('<0.05', lambda g: g < .05), ('0.05-0.10', lambda g: g >= .05))), sep='\t')
v = table(S, ['hg8r'], ['L30'], ['l2_la'], ['0', '1'])['hg8r', 'L30', 'l2_la']; acc = []; small = 0
for (x, r), q in v.items():
    if not q or not q['right']: continue
    W = f'{D}/{S}/hg8r/L30/s{x}/r{r}'; tc = {m['mutation_id']: m['clone'] for m in s.tsv(W + '/in/truth.tsv')}; J = {j['cluster_id']: j['parent_id'] for j in s.tsv(W + '/l2_la/run.joint_tree.tsv')}
    t = next(j for j in J if J[j] == 'root'); p = next(j for j in J if J[j] == t); ch = next(j for j in J if J[j] == p); want = {'2': p, '3': ch}
    L = [(tc[m['mutation_id']], m['clone_id']) for m in s.tsv(W + '/l2_la/map.tsv') if tc[m['mutation_id']] in want]; acc.append(sum(want[a] == b for a, b in L) / len(L)); small += min(q['n']) < 10
acc.sort(); print(f'right trees {len(acc)}: SNVs of parent / child placed in the right one of the two, median {acc[len(acc)//2]:.2f}, range {acc[0]:.2f}-{acc[-1]:.2f}; smallest cluster < 10 SNVs in {small}')
for a in ('l2_oa', 'l2_la'):
    v = table(S, ['hg8r'], ['M30'], [a], ['0', '1'])['hg8r', 'M30', a]; print('M30', a, 'over-split fits (true CCF | fitted CCFs, SNVs):', '; '.join(f"{q['true'][0]:.2f} | {q['fit']} {q['n']}" for q in v.values() if q and q['over']))
