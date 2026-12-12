#!/usr/bin/env python3
"""Clustering scores per tree (autoexp 20261212). usage: score_cl.py <grid cfg dir> <feature> [delta]
Per seed: K_true (clones with >=1 input SNV), K_inf, one2one (strict.py rule), kright, c_one2one (truth after merging
parent-child edges with CCF difference < delta, trunk included; default 0.1), subfound (non-trunk true clones whose SNV
majority cluster has them as majority clone and purity >= 0.7). Prints TSV rows + a summary line."""
import csv, glob, sys, collections
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
W, F = sys.argv[1], sys.argv[2]; dl = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
def o2o(tc, cl):
    bc = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in cl.items():
        if m in tc: bc[c][tc[m]] += 1; bt[tc[m]][c] += 1
    cm = [x.most_common(1)[0][0] for x in bc.values()]; tm = [x.most_common(1)[0][0] for x in bt.values()]
    return int(len(bc) == len(bt) and len(set(cm)) == len(cm) and len(set(tm)) == len(tm)), bc, bt
print('seed\tK_true\tK_inf\tone2one\tkright\tc_one2one\tsubfound\tn_sub')
tot = collections.Counter(); N = 0
for f in sorted(glob.glob(f'{W}/{F}/clusters/clusters_s*.tsv')):
    s = f.split('_s')[-1][:-4]; I = f'{W}/in/in{s}'
    cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
    ids = set(r['mutation_id'] for r in tsv(f'{I}/data_hp.tsv'))
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv') if r['mutation_id'] in ids}
    tt = {r['clone']: (r['parent'], float(r['true_ccf'])) for r in tsv(f'{I}/truth_tree.tsv')}
    a, bc, bt = o2o(tc, cl); kt = len(set(tc.values())); ki = len(set(cl.values()))
    rep = {c: c for c in tt}
    def root(c):
        while rep[c] != c: c = rep[c]
        return c
    for c, (p, x) in tt.items():
        if p in tt and abs(tt[p][1] - x) < dl: rep[root(c)] = root(p)
    cc = {m: root(c) for m, c in tc.items()}; b = o2o(cc, cl)[0]
    sub = [c for c in bt if tt[c][0] not in ('root',)]; fnd = 0
    for c in sub:
        k = bt[c].most_common(1)[0][0]; mc, nm = bc[k].most_common(1)[0]
        fnd += mc == c and nm / sum(bc[k].values()) >= 0.7
    print(f'{s}\t{kt}\t{ki}\t{a}\t{int(kt == ki)}\t{b}\t{fnd}\t{len(sub)}')
    tot.update(one2one=a, kright=int(kt == ki), c_one2one=b, subfound=fnd, n_sub=len(sub)); N += 1
print(f'# {W.split("/")[-1]} {F} trees {N}: one2one {tot["one2one"]} kright {tot["kright"]} c_one2one {tot["c_one2one"]} subfound {tot["subfound"]}/{tot["n_sub"]}')
