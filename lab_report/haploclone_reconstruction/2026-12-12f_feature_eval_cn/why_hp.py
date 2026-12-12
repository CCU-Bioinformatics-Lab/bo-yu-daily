"""Why the HP arm loses in CN regions (2026-12-12): for trees where hp is wrong in CN but right in 1+1 (same tree), classify:
K fewer / K more / SNVs misassigned / shape wrong; and for misassigned SNVs, the share sitting in gained segments
(own-HP copies >= 2), where multiplicity 1 vs 2 changes VAF. usage: python3 why_hp.py > why_hp.txt"""
import sys, csv, collections
sys.path.insert(0, '../2026-12-12c_feature_eval_hp'); import score as s1
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
D1 = '/bip8_disk/boyu114/feature_eval_20261212_data/hp'; D3 = '/bip8_disk/boyu114/feature_eval_20261212_data/cn'
typ = collections.Counter(); mis_gain = mis_all = snv_gain = snv_all = 0
for s in L + B:
    a = s1.score(f'{D1}/s{s}', 'hp'); b = s1.score(f'{D3}/s{s}', 'hp')
    if not (a['exact'] and not b['exact']): continue
    t = 'K fewer' if b['ki'] < b['kt'] else 'K more' if b['ki'] > b['kt'] else 'SNVs misassigned' if not b['o2o'] else 'shape wrong'
    typ[t] += 1
    W = f'{D3}/s{s}'; tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    ic = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/hp_map.tsv')}
    maj = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): maj[c][tc[m]] += 1
    lab = {c: x.most_common(1)[0][0] for c, x in maj.items()}
    for r in tsv(f'{W}/in/data_hp.tsv'):
        m = r['mutation_id']
        if m not in ic: continue
        h = r['snv_hp']; own = int(r['cn_hp' + h[-1]]) if h in ('HP1', 'HP2') else 1
        g = own >= 2; snv_all += 1; snv_gain += g
        if lab[ic[m]] != tc[m]: mis_all += 1; mis_gain += g
print('trees right in 1+1 but wrong with CN (hp arm):', sum(typ.values()), dict(typ))
print(f'SNVs in gained own-HP segments: {snv_gain}/{snv_all} = {snv_gain/snv_all:.2f}; among misassigned SNVs: {mis_gain}/{mis_all} = {mis_gain/max(mis_all,1):.2f}')
