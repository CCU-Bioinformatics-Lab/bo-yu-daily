"""usage: python3 round2.py   right / loose / error direction per set, level, arm; paired sign test by tree against joint; fate of the fake SNVs and of the true SNVs"""
import csv, math, os, re, subprocess, sys, collections
H = os.path.dirname(os.path.abspath(__file__)); D = '/bip8_disk/boyu114/proof_split_20261222_data'
sys.argv = ['x', 'test', '', '', '']; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(H + '/score.py').read())
t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); R3 = '012'
def shape(W, a):
    n = re.sub(r':[\d.eE+-]+', '', open(f'{W}/{a}/tree.nwk').read().strip()); k = len(re.findall(r'\d+', n)); n = re.sub(r'\d+', 'x', n)
    return {('(((x)x)x)root;'): 'chain', '((x,x)x)root;': 'sib'}.get(n, 'fewer' if k < 3 else 'more' if k > 3 else 'other')
def sign(d):
    u, w = sum(x > 0 for x in d), sum(x < 0 for x in d); n = u + w
    return u, w, len(d) - n, min(1, 2 * sum(math.comb(n, i) for i in range(min(u, w) + 1)) / 2 ** n) if n else 1
res = {}
for S_, lv, arms in (('test', 'ont', ['joint', 'v2_ba']), ('test', 'hg8', ['joint', 'v2_ba', 'v2_b', 'v2_a']), ('chain', 'ont', ['joint', 'v2_ba']), ('chain', 'hg8', ['joint', 'v2_ba', 'v2_b', 'v2_a'])):
    print('==', S_, lv, '\narm\tright\tloose\tCCFs\tsib\tchain\tfewer\tmore\tother\tfakes in tree\ttrue SNVs left out')
    for a in arms:
        c = collections.Counter(); per = {}; miss = 0; fk = fn = tl = tn = 0
        for x in t(f'{H}/{S_}.tsv'):
            per[x['seed']] = 0
            for r in R3:
                W = f"{D}/{S_}/{lv}/s{x['seed']}/r{r}"; q = one(W, a, x)
                if not q: miss += 1; continue
                for k in ('right', 'loose', 'ccf'): c[k] += q[k]
                per[x['seed']] += q['right']; c[shape(W, a)] += 1
                tr = {m['mutation_id']: m['clone'] for m in t(W + '/in/truth.tsv')}; ids = [m['mutation_id'] for m in t(f'{W}/{a}/a1.tsv')]; kept = {m['mutation_id'] for m in t(f'{W}/{a}/map.tsv') if m['clone_id'] not in ('-1', '')}
                for m in ids:
                    if tr.get(m, '0') == '0': fn += 1; fk += m in kept
                    else: tn += 1; tl += m not in kept
        res[S_, lv, a] = per; print(a, *(c[k] for k in ('right', 'loose', 'ccf', 'sib', 'chain', 'fewer', 'more', 'other')), f'{fk}/{fn}', f'{tl}/{tn}', f'missing {miss}' if miss else '', sep='\t')
print('\nby tree against joint (better, worse, tie, two-sided p)')
for lv, sets in (('hg8', ['test', 'chain']), ('hg8', ['test']), ('hg8', ['chain']), ('ont', ['test', 'chain'])):
    for a in ('v2_ba', 'v2_b', 'v2_a'):
        if any((s_, lv, a) not in res for s_ in sets): continue
        print(lv, '+'.join(sets), a, sign([res[s_, lv, a][k] - res[s_, lv, 'joint'][k] for s_ in sets for k in res[s_, lv, a]]))
for S_ in ('test', 'chain'): print(S_, 'per tree /3, hg8:', {k: tuple(res[S_, 'hg8', a][k] for a in ('joint', 'v2_ba', 'v2_b', 'v2_a')) for k in res[S_, 'hg8', 'joint']})
