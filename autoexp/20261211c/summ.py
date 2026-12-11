#!/usr/bin/env python3
"""Summary per cell x feature: strict one-to-one (same rule as autoexp/20261211b/strict.py one2one, copied verbatim),
pure-found subclones (sum of pure_* columns of eval_grid score.tsv, CCF < 1 bins), tree_exact, and, when seglog exists,
SNV-weighted CN state accuracy (unoriented). usage: summ.py '<cell glob>' FEAT [FEAT ...]"""
import csv, glob, sys, collections, os
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def one2one(I, f):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
    bc = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in cl.items():
        if m in tc: bc[c][tc[m]] += 1; bt[tc[m]][c] += 1
    cm = [x.most_common(1)[0][0] for x in bc.values()]; tm = [x.most_common(1)[0][0] for x in bt.values()]
    return len(bc) == len(bt) and len(set(cm)) == len(cm) and len(set(tm)) == len(tm)
feats = sys.argv[2:]
print('cell\tfeat\ttrees\tone2one\tpure\ttree_exact\tcn_ok_snvw')
for W in sorted(glob.glob(sys.argv[1])):
    for F in feats:
        fs = sorted(glob.glob(f'{W}/{F}/clusters/clusters_s*.tsv'))
        if not fs: continue
        o = sum(one2one(f'{W}/in/in{f.split("_s")[-1][:-4]}', f) for f in fs)
        sc = tsv(f'{W}/{F}/score.tsv') if os.path.exists(f'{W}/{F}/score.tsv') else []
        pure = sum(int(r[k]) for r in sc for k in ('pure_lt0.2', 'pure_0.2-0.5', 'pure_0.5-0.8') if r[k] != 'NA')
        te = sum(r['tree_exact'] == '1' for r in sc)
        sl = glob.glob(f'{W}/seglog/{F}_s*.tsv'); n = a = 0
        for p in sl:
            for r in tsv(p): n += int(r['n_snv']); a += int(r['n_snv']) * int(r['state_ok_unoriented'])
        print(f'{W.rstrip("/").split("/")[-1]}\t{F}\t{len(fs)}\t{o}\t{pure}\t{te}\t{a / n if n else float("nan"):.3f}')
