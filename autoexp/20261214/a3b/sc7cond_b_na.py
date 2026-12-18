"""Run frozen sc7.py (md5 ad6ed5b3, unchanged) on inputs where snv_hp may be "NA" (artefact with tied/no alt across HPs).
Only change: scratch_method.load reads NA rows as HP1 (tie -> HP1). usage: python3 sc4_na.py <W> <eps>"""
import sys, runpy
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
import scratch_method as sm
_orig = sm.load
def load(W):
    import csv, numpy as np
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
runpy.run_path('/bip8_disk/boyu114/main_work/autoexp/20261214/a3b/sc7cond_b.py', run_name='__main__')
