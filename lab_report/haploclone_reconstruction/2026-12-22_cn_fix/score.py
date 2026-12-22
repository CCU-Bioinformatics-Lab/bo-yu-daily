"""Score every arm on N1 (30 draws) with autoexp 20261221 score_cl.score(). usage: python3 score.py > summary.txt"""
import collections, csv, math, os, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261221')
import score_cl as s
s.DATA = '/bip8_disk/boyu114/cn_fix_20261222_data'
T = s.tsv(os.path.dirname(os.path.abspath(__file__)) + '/N1.tsv'); ARMS = ['base_old', 'base', 'int_old', 'int', 'mean', 'oracle']
R = {(a, t['seed'], r): s.score(a, 'N1', t['seed'], r, t['pair']) for a in ARMS for t in T for r in range(3)}
print('arm\ttree/30\tK right\tover\tunder\tmissing')
for a in ARMS:
    v = [R[a, t['seed'], r] for t in T for r in range(3)]; ok = [x for x in v if x]
    print(a, sum(x['tree_ok'] for x in ok), sum(x['k_ok'] for x in ok), sum(x['k_ans'] > x['k_true'] for x in ok), sum(x['k_ans'] < x['k_true'] for x in ok), v.count(None), sep='\t')
print('\nseed\tkind\tccf\twgd\tpurity\tplatform\tK true\t' + '\t'.join(ARMS) + '\t(trees right of 3; answered K)')
n = {}
for t in T:
    c = []
    for a in ARMS:
        v = [R[a, t['seed'], r] for r in range(3)]; n[a, t['seed']] = sum(bool(x and x['tree_ok']) for x in v)
        c.append(f"{n[a, t['seed']]} ({','.join(str(x['k_ans']) if x else '-' for x in v)})")
    print(t['seed'], t['kind'], t['ccf'], t['wgd'], t['purity'], t['platform'], (R['oracle', t['seed'], 0] or {}).get('k_true'), *c, sep='\t')
print()
for a, b in [('base', 'mean'), ('base', 'int'), ('base_old', 'base'), ('int_old', 'int')]:
    w = sum(n[b, t['seed']] > n[a, t['seed']] for t in T); l = sum(n[b, t['seed']] < n[a, t['seed']] for t in T); m = w + l
    p = min(1, 2 * sum(math.comb(m, i) for i in range(min(w, l) + 1)) / 2 ** m) if m else 1
    print(f'{a} -> {b}: trees better {w}, worse {l}, sign test p {p:.2f}')
print('close-pair trees only:', {a: f"{sum(n[a, t['seed']] for t in T if t['pair'])}/{3 * sum(bool(t['pair']) for t in T)}" for a in ARMS}, '| other trees:', {a: f"{sum(n[a, t['seed']] for t in T if not t['pair'])}/{3 * sum(not t['pair'] for t in T)}" for a in ARMS})
