"""K of SC4 on the fixed 50 trees vs the HP clustering and the pair rule. Truth K = clones with >= 5 phased SNVs in that arm's input.
usage: python3 score_sc4_50.py > summary_sc4_50.txt"""
import csv, collections, os
D = '/bip8_disk/boyu114/feature_eval_20261212_data/'; T = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rule = {l.split()[0]: int(l.split()[2]) for l in open('result_rule_explore.txt')}
for a in ('raw', 'alt2'):
    R = {}
    for s in rule:
        W = f'{D}bayesk_20261217/sc4/{a}/s{s}'
        if not os.path.exists(W + '/sc4_map.tsv'): print(a, 'missing', s); continue
        tc = {r['mutation_id']: r['clone'] for r in T(f'{D}pairs/s{s}/in/truth.tsv')}
        n = collections.Counter(tc[r['mutation_id']] for r in T(W + '/in/data_hp.tsv'))
        R[s] = (sum(v >= 5 for v in n.values()), len({r['clone_id'] for r in T(W + '/sc4_map.tsv')}), dict(n))
    print(f'SC4 {a}: n {len(R)} | truth K {dict(collections.Counter(r[0] for r in R.values()))} | K right {sum(r[0]==r[1] for r in R.values())} | under {sum(r[1]<r[0] for r in R.values())} | over {sum(r[1]>r[0] for r in R.values())}')
    for s, r in R.items():
        if r[0] != r[1] or s in ('4', '24', '28', '30'): print('  s' + s, 'truth', r[0], 'SC4', r[1], 'pair rule', rule[s], r[2])
