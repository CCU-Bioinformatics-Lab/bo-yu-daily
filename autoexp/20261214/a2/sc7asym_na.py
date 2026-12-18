"""A2 (autoexp 20261214): SC7 (frozen r3/sc7.py, unchanged) with an asymmetric VAF error model.
scratch_method.pr is replaced BEFORE sc7.py is loaded: p = c(1-a) + (1-c)b, a = SC7_E (alt->ref + HP mis-tag), b = SC7_B (ref->alt).
SC7 symmetric model is the special case b = a. NA snv_hp handling as r3/sc7_na.py. usage: SC7_E=a SC7_B=b python3 sc7asym_na.py <W> <eps>"""
import sys, os, runpy
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
import scratch_method as sm
A, Bq = float(os.environ['SC7_E']), float(os.environ['SC7_B'])
def pr(c):
    c = np.clip(c, 0, 1); return c * (1 - A) + (1 - c) * Bq
sm.pr = pr
_orig = sm.load
def load(W):
    import csv
    rows = list(csv.DictReader(open(f'{W}/in/data_hp.tsv'), delimiter='\t'))
    if all(r['snv_hp'] != 'NA' for r in rows): return _orig(W)
    ids = [r['mutation_id'] for r in rows]
    h = [r['snv_hp'][-1] if r['snv_hp'] != 'NA' else '1' for r in rows]
    a = np.array([int(r[f'alt_hp{x}']) for r, x in zip(rows, h)], float)
    n = a + np.array([int(r[f'ref_hp{x}']) for r, x in zip(rows, h)], float)
    idx = {m: i for i, m in enumerate(ids)}; pairs = []
    for r in csv.DictReader(open(f'{W}/in/pairs.tsv'), delimiter='\t'):
        i, j = idx.get(r['mutation_i']), idx.get(r['mutation_j'])
        if i is None or j is None: continue
        pairs.append((i, j, int(r['n11']), int(r['n10']), int(r['n01']), int(r['n00'])))
    return ids, a, n, pairs
sm.load = load
sys.argv = ['sc7.py'] + sys.argv[1:]
g = runpy.run_path('/bip8_disk/boyu114/main_work/autoexp/20261213b/r3/sc7.py', run_name='__main__')
