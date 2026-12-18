"""K + topology only (user 2026-12-18: SNV mixing does not matter). Right = same number of clones AND same unlabelled rooted shape.
Truth = clones with >= 5 phased SNVs after alt>=2 (as score_rule.py); smaller ones are contracted into their parent.
usage: python3 score_tree.py > summary_tree.txt"""
import csv, collections, sys
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
from eval_diplosim_haploclone import newick_parents
D = '/bip8_disk/boyu114/feature_eval_20261212_data/'; O = D + 'bayesk_20261217/'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def shape(par):
    kids = collections.defaultdict(list)
    for c, p in par.items(): kids[p if p in par else 'ROOT'].append(c)
    f = lambda c: '(' + ''.join(sorted(f(k) for k in kids[c])) + ')'
    return f('ROOT')
NAME = {'((()()))': 'branch', '(((())))': 'line', '((()))': '2-line', '(()())': 'forest2', '(()(()))': 'forest', '(()()())': 'forest3', '(())': 'one'}
def one(st, s, arm):
    W = O + ('fresh/' if st == 'fresh' else '') + 's' + s; I = W + '/in' if st == 'fresh' else D + f'pairs/s{s}/in'
    tc = {r['mutation_id']: r['clone'] for r in tsv(I + '/truth.tsv')}
    tt = tsv(I + '/truth_tree.tsv'); tp = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
    n = collections.Counter(tc[r['mutation_id']] for r in tsv(W + '/data_hp.alt2.tsv') if r['snv_hp'] in ('HP1', 'HP2'))
    for c in [c for c in tp if n[c] < 5]:
        for x in tp:
            if tp[x] == c: tp[x] = tp[c]
        del tp[c]
    used = {r['clone_id'] for r in tsv(f'{W}/tree/{arm}.tsv')}
    ip = newick_parents(open(f'{W}/tree/{arm}.nwk').read()); ip = {c: p for c, p in ip.items() if c in used}
    kc = len({r['cluster_id'] for r in tsv(W + '/run_m2.precluster.tsv')})
    a, b = shape(tp), shape(ip)
    return dict(kt=len(tp), kc=kc, ki=len(ip), t=NAME.get(a, a), i=NAME.get(b, b), k=len(tp) == len(ip), ok=a == b,
                ccf='/'.join(f'{ccf[c]:.3f}({n[c]})' for c in sorted(tp, key=lambda c: -ccf[c])))
sets = {'old': [l.split()[0] for l in open('result_minalt.txt') if l[0].isdigit()], 'fresh': open('fresh_seeds.txt').read().split()}
rule = {l.split()[0]: l.split()[1:] for f in ('result_rule_explore.txt', 'result_fresh.txt') for l in open(f)}
R = {a: {(st, s): one(st, s, a) for st in sets for s in sets[st]} for a in ('w100', 'w1', 'vaf')}
for a, r in R.items():
    for st in ('old', 'fresh', 'all'):
        v = [x for (q, _), x in r.items() if st in (q, 'all')]
        print(f'{a:5s}{st:6s} n {len(v)} | K right {sum(x["k"] for x in v)} | K+topology right {sum(x["ok"] for x in v)} | by truth ' +
              ' '.join(f'{t} {sum(x["ok"] for x in v if x["t"] == t)}/{sum(x["t"] == t for x in v)}' for t in sorted({x['t'] for x in v})))
for x, y in (('w100', 'vaf'), ('w1', 'vaf'), ('w1', 'w100')):
    b = sum(R[x][q]['ok'] and not R[y][q]['ok'] for q in R[x]); c = sum(R[y][q]['ok'] and not R[x][q]['ok'] for q in R[x]); m = b + c
    print(f'{x} vs {y}: {b}:{c} p {min(1, 2 * sum(comb(m, i) for i in range(min(b, c) + 1)) / 2 ** m) if m else 1:.2g}')
for a in ('w100', 'w1'):
    print(f'--- wrong, {a}: set seed | K truth / clusters / tree | true shape -> tree shape | CCF(SNVs) | pair rule fixes K')
    for (st, s), x in R[a].items():
        if not x['ok']: print(st, s, '|', x['kt'], x['kc'], x['ki'], '|', x['t'], '->', x['i'], '|', x['ccf'], '|', 'rule' if x['kc'] < x['kt'] == int(rule[s][1]) else '')
