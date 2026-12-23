"""usage: python3 score_all.py <set> <cond:draws:arm,arm> ... [--rows]   scores as in ../2026-12-22_loss_evidence/score.py; then arm pairs, paired by tree (sign-flip test over trees)"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + '/../2026-12-22_loss_evidence')
argv, sys.argv = sys.argv, ['x', 'pilot']
import score as sc
sc.D = '/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222'; import importlib.util, collections
src = open(HERE + '/../2026-12-22_loss_evidence/analyse.py').read(); ns = {}; exec(src[src.index('import collections'):src.index("S = sys.argv[1]")] + src[src.index('def flip'):src.index('CONDS =')], ns); test = ns['test']
S = argv[1]; V = {}
print('cond\tarm\tright\ttree\tover\tunder\tmissing')
for q in argv[2:]:
    if q[0] == '-': continue
    c, n, arms = q.split(':'); sc.HERE = HERE; X = [x['seed'] for x in sc.s.tsv(f"{HERE}/{S}_{'near' if c[0] in 'TC' else 'chain'}.tsv")]
    for a in arms.split(','):
        v = V[c, a] = {(s, r): sc.one(f'{sc.D}/{S}/hg8r/{c}/s{s}/r{r}', a) for s in X for r in range(int(n))}; ok = [x for x in v.values() if x]
        print(c, a, *(f'{sum(x[k] for x in ok)}/{len(ok)}' for k in ('right', 'tree', 'over', 'under')), len(v) - len(ok), sep='\t')
        if '--rows' in argv: [print('    ', *k, 'true', x and x['true'], 'fit', x and x['fit'], 'n', x and x['n'], 'RIGHT' if x and x['right'] else '') for k, x in v.items()]
print()
for c in dict.fromkeys(k[0] for k in V):
    for a, b in (('l2_oa', 'l3_la'), ('l2_la', 'l3_la')):
        if (c, a) in V and (c, b) in V: [print(c, a, '->', b, key, test(V[c, a], V[c, b], key), sep='\t') for key in ('right', 'tree', 'over')]
