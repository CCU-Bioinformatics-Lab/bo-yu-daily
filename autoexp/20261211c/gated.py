#!/usr/bin/env python3
"""T10 (autoexp 20261211c): pair-gated topology. Clusters + their CCFs from a feature's MAP (SRC, default TC); same-read pairs
decide nesting, otherwise branch (the DUMB rule). For clusters X (higher CCF) and Y: nest(X,Y) = cross pairs (same HP, both
SNVs on a single-copy HP per data_hp cn_hp) with n11 >= 1, one SNV of X seen alone (X-only reads >= 1) and no Y-only reads;
sib(X,Y) = pairs with n11 == 0 and both sides >= 1. Clusters are placed in decreasing CCF: parent = the placed cluster with
capacity >= ccf(Y) and the largest nest - sib (> 0); if none is > 0, the DUMB rule (highest-CCF placed cluster with capacity).
Writes OUT/maps/r_s<seed>_map.{tsv,nwk} like dumb.py. usage: gated.py CELL OUT [SRC]"""
import csv, sys, os, glob, re, collections
cell, out = sys.argv[1], sys.argv[2]; SRC = sys.argv[3] if len(sys.argv) > 3 else 'TC'
os.makedirs(out + '/maps', exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for mp in glob.glob(f'{cell}/{SRC}/maps/r_s*_map.tsv'):
    s = re.search(r'r_s(\d+)_map', mp).group(1); I = f'{cell}/in/in{s}'
    rows = tsv(mp); cc = collections.defaultdict(list)
    for r in rows: cc[r['cluster_id']].append(float(r['ccf']))
    ccf = {c: sum(v) / len(v) for c, v in cc.items()}; clu = {r['mutation_id']: r['cluster_id'] for r in rows}
    d = {r['mutation_id']: r for r in tsv(f'{I}/data_hp.tsv')}
    def cn1(m, hp):
        r = d.get(m)
        return r is not None and r['snv_hp'] == hp and r['cn_hp1' if hp == 'HP1' else 'cn_hp2'] == '1'
    nest = collections.Counter(); sib = collections.Counter()
    if os.path.exists(f'{I}/pairs.tsv'):
        for r in tsv(f'{I}/pairs.tsv'):
            a, b = r['mutation_i'], r['mutation_j']
            if a not in clu or b not in clu or clu[a] == clu[b] or not (cn1(a, r['hap']) and cn1(b, r['hap'])): continue
            n11, n10, n01 = int(r['n11']), int(r['n10']), int(r['n01'])
            if ccf[clu[a]] < ccf[clu[b]]: a, b, n10, n01 = b, a, n01, n10   # a = higher-CCF cluster
            X, Y = clu[a], clu[b]
            if n11 >= 1 and n10 >= 1 and n01 == 0: nest[(X, Y)] += 1
            elif n11 == 0 and n10 >= 1 and n01 >= 1: sib[(X, Y)] += 1
    order = sorted(ccf, key=lambda c: -ccf[c]); par = {order[0]: 'root'}; res = {order[0]: ccf[order[0]]}
    for c in order[1:]:
        fit = [p for p in par if res[p] >= ccf[c] - 1e-9]
        sc = {p: nest[(p, c)] - sib[(p, c)] for p in fit}
        good = [p for p in fit if sc[p] > 0]
        if good: p = max(good, key=lambda p: (sc[p], -ccf[p]))
        else: p = max(fit, key=lambda p: ccf[p]) if fit else max(par, key=lambda p: res[p])
        par[c] = p; res[p] -= ccf[c]; res[c] = ccf[c]
    with open(f'{out}/maps/r_s{s}_map.tsv', 'w') as o:
        o.write('mutation_id\tclone_id\tcluster_id\n')
        for r in rows: o.write(f"{r['mutation_id']}\t{r['cluster_id']}\t{r['cluster_id']}\n")
    ch = collections.defaultdict(list)
    for c, p in par.items(): ch[p].append(c)
    def nw(n): return ('(' + ','.join(nw(x) for x in ch[n]) + ')' if ch[n] else '') + n
    open(f'{out}/maps/r_s{s}_map.nwk', 'w').write(nw('root') + ';\n')
