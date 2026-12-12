"""Group-level ("structure") scoring (outer loop 1, A; user goal 2026-11-17: clone count, CCF matched within 0.05, tree).
structure-exact = K right AND clusters matched to true clones by minimum total |CCF difference| (all permutations; K <= 6) with every
matched |diff| <= TOL AND each true clone's parent maps to the matched inferred parent (trunk: root). Inferred CCF: mode 'vaf' (default) = pooled own-HP alt fraction of the SNVs assigned to the cluster (1+1, purity 1); mode 'tool' = map.tsv 'ccf'.
Per-SNV assignment is ignored. usage: from gscore import gscore; gscore(W, arm) -> dict(gk, gccf, gexact)"""
import csv, itertools, sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
from eval_diplosim_haploclone import newick_parents
TOL = 0.05
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def gscore(W, arm, mode='vaf'):
    tt = tsv(f'{W}/in/truth_tree.tsv'); tc = {r['clone']: float(r['true_ccf']) for r in tt}; tp = {r['clone']: r['parent'] for r in tt}
    ic = {}; a = collections.Counter(); n = collections.Counter()
    obs = {}
    for r in tsv(f'{W}/in/data_hp.tsv'):
        h = r['snv_hp'].lower()
        if h != 'na': obs[r['mutation_id']] = (int(r[f'alt_{h}']), int(r[f'alt_{h}']) + int(r[f'ref_{h}']))
    for r in tsv(f'{W}/{arm}_map.tsv'):
        ic[r['clone_id']] = float(r['ccf'])
        if r['mutation_id'] in obs: a[r['clone_id']] += obs[r['mutation_id']][0]; n[r['clone_id']] += obs[r['mutation_id']][1]
    if mode == 'vaf': ic = {c: (a[c] / n[c] if n[c] else 0.0) for c in ic}
    ip = newick_parents(open(f'{W}/{arm}_map.nwk').read())
    T = list(tc); I = list(ic)
    if len(T) != len(I) or len(T) > 6: return dict(gk=int(len(T) == len(I)), gccf=0, gexact=0)
    best = min(itertools.permutations(I), key=lambda p: sum(abs(tc[t] - ic[i]) for t, i in zip(T, p)))
    m = dict(zip(T, best)); gccf = all(abs(tc[t] - ic[m[t]]) <= TOL for t in T)
    ok = all((ip.get(m[t]) is None or ip.get(m[t]) not in m.values()) if tp[t] == 'root' else ip.get(m[t]) == m[tp[t]] for t in T)
    return dict(gk=1, gccf=int(gccf), gexact=int(gccf and ok))
