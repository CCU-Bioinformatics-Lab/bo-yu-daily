"""Branching trees whose clustering is right (one-to-one) but shape still wrong with pairs: how many read pairs link the two
sibling subclones (any reads; and pairs with >=1 read carrying one of the two). usage: python3 why.py > why.txt"""
import csv, sys
sys.path.insert(0, '../2026-12-12c_feature_eval_hp'); import score as s1
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]; D2 = "/bip8_disk/boyu114/feature_eval_20261212_data/pairs"
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for s in B:
    W = f'{D2}/s{s}'; r = s1.score(W, 'hpp')
    tt = tsv(f'{W}/in/truth_tree.tsv'); trunk = next(x['clone'] for x in tt if x['parent'] == 'root')
    sib = [x['clone'] for x in tt if x['parent'] == trunk]
    tc = {x['mutation_id']: x['clone'] for x in tsv(f'{W}/in/truth.tsv')}
    n = sum(1 for p in tsv(f'{W}/in/pairs.tsv') if {tc[p['mutation_i']], tc[p['mutation_j']]} == set(sib))
    print(s, 'o2o' if r['o2o'] else 'cluster-wrong', 'exact' if r['exact'] else 'shape-wrong', 'sibling pairs', n)
