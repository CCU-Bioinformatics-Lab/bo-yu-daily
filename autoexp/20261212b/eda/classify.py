"""EDA 2026-12-12b: re-classify the hpp (HP pre-clustering + read pairs) failures on the 50 balanced 1+1 trees.
Per tree: shape, hpp result type, smallest subclone CCF / SNV count, expected alt reads per SNV of smallest clone on its HP (40x/2*CCF),
min parent-child CCF gap, sibling CCF sum, and informative read-pair counts between true clone pairs (pairs.tsv, n10+n01 / n11).
usage: python3 classify.py > classify.txt"""
import sys, collections, csv
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, tsv
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
D = '/bip8_disk/boyu114/feature_eval_20261212_data/pairs'
cnt = collections.Counter()
print('seed\tshape\tresult\tki/kt\tmin_ccf\tmin_snv\texp_alt\tgap_pc\tsib_sum\tpairs_by_clonepair(n11/n10+n01)')
for shape, ss in (('linear', L), ('branch', B)):
    for s in ss:
        W = f'{D}/s{s}'; r = score(W, 'hpp')
        typ = 'EXACT' if r['exact'] else 'K-fewer' if r['ki'] < r['kt'] else 'K-more' if r['ki'] > r['kt'] else 'misassign' if not r['o2o'] else 'shape'
        tt = tsv(f'{W}/in/truth_tree.tsv'); tc = {x['mutation_id']: x['clone'] for x in tsv(f'{W}/in/truth.tsv')}
        n = collections.Counter(tc.values()); ccf = {x['clone']: float(x['true_ccf']) for x in tt}; par = {x['clone']: x['parent'] for x in tt}
        sub = [c for c in ccf if par[c] != 'root']
        mc = min(ccf[c] for c in sub); ms = min(n[c] for c in sub)
        gap = min(ccf[par[c]] - ccf[c] for c in sub if par[c] in ccf) if shape == 'linear' or True else None
        sib = sum(ccf[c] for c in sub if par[par[c]] == 'root' if par[c] in par) if shape == 'branch' else float('nan')
        pc = collections.defaultdict(lambda: [0, 0])
        for x in tsv(f'{W}/in/pairs.tsv'):
            a, b = sorted((tc[x['mutation_i']], tc[x['mutation_j']]))
            if a == b: continue
            pc[(a, b)][0] += int(x['n11']); pc[(a, b)][1] += int(x['n10']) + int(x['n01'])
        cnt[(shape, typ)] += 1
        print(s, shape, typ, f"{r['ki']}/{r['kt']}", round(mc, 3), ms, round(20 * mc, 2), round(gap, 3), round(sib, 3),
              ' '.join(f'{a}-{b}:{v[0]}/{v[1]}' for (a, b), v in sorted(pc.items())), sep='\t')
print('--- counts')
for k, v in sorted(cnt.items()): print(v, *k, sep='\t')
