#!/usr/bin/env python3
"""T1b (autoexp 20261211c, outer_1 borrowed method 1): same as t1_order.py but the constraints come from same-HP read pairs
(diplosim _pairs.tsv, observed counts, true clone labels): per pair of SNVs of clones X != Y with N11 >= 2: same lineage,
direction X anc Y if N01 == 0 and N10 >= 2 (Y anc X symmetric); N11 == 0 with N10, N01 >= 2: different branches.
Votes per clone pair, majority (>= MINV votes) -> constraint. Output adds the number of pair constraints.
T1 (autoexp 20261211c): upper bound of read-derived CN-ancestry constraints on single-sample tree ambiguity.
Truth only (perfect clusters, perfect phasing). For each subclonal copy-REMOVING event (loss_h / cnloh_h) in clone E at a
position carrying an SNV of clone X != E on the same haplotype h: the SNV's hVAF shows the deficit iff X is an ancestor of E
-> constraint "X anc E" or "X not-anc E" (needs >= MINSNV SNVs per (X, E)). Gains are ignored (need multiplicity).
Counts topologies satisfying the sum rule (children CCF sum <= parent CCF + TOL) with and without the constraints.
usage: t1_order.py SIMDIR [SIMDIR ...]  -> one line per tree"""
import csv, sys, itertools, collections
MINSNV, TOL = 3, 0.0
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
print('sim\tn_clones\tn_cons\ttopo_sum\ttopo_sum_cons\ttruth_in_sum\ttruth_in_cons\tn_pairs')
for d in sys.argv[1:]:
    E = tsv(f'{d}/diplosim_treeedges.tsv'); P = tsv(f'{d}/diplosim_cloneprops.tsv')
    prop = {r['Clone']: float(r['Proportion']) for r in P if r['Is_Normal'] != 'Yes'}
    par = {r['Child']: r['Parent'] for r in E if r['Child'] in prop}
    root = [c for c in prop if par.get(c) not in prop][0]
    ch = collections.defaultdict(list)
    for c, p in par.items():
        if p in prop: ch[p].append(c)
    tot = sum(prop.values())
    def sub(c): return prop[c] + sum(sub(x) for x in ch[c])
    ccf = {c: sub(c) / tot for c in prop}
    def anc(x, e):   # x strict ancestor of e
        while e in par and par[e] in prop:
            e = par[e]
            if e == x: return True
        return False
    allele = {r['VAR_POS']: r['ALLELE'] for r in tsv(f'{d}/truth/snv_edges.tsv')}
    snvclone, rem = {}, collections.defaultdict(list)
    for r in tsv(f'{d}/truth/events.tsv'):
        ev = r['EVENTS'].split(',')
        if 'snv' in ev: snvclone[r['VAR_POS']] = r['CLONE']
        for e in ev:
            if e[:5] in ('loss_', 'cnloh'): rem[r['VAR_POS']].append((r['CLONE'], e[-1]))
    ev_n = collections.Counter(); ev_n_sr = collections.Counter()
    for pos, L in rem.items():
        x = snvclone.get(pos)
        for e, h in L:
            if x is None or x == e or x not in prop or e not in prop: continue
            if allele.get(pos) == h: ev_n[(x, e, anc(x, e))] += 1
            ev_n_sr[(x, e, anc(x, e))] += 1   # SR: hap unknown -> only total-VAF deficit, diluted (counted for reference)
    vote = collections.defaultdict(collections.Counter)
    for r in tsv(f'{d}/diplosim_pairs.tsv'):
        x, y = snvclone.get(r['VAR_POS_I']), snvclone.get(r['VAR_POS_J'])
        if x is None or y is None or x == y or x not in prop or y not in prop: continue
        n11, n10, n01 = int(r['N11']), int(r['N10']), int(r['N01'])
        if n11 >= 2 and n01 == 0 and n10 >= 2: vote[(x, y)]['anc'] += 1
        elif n11 >= 2 and n10 == 0 and n01 >= 2: vote[(y, x)]['anc'] += 1
        elif n11 == 0 and n10 >= 2 and n01 >= 2: vote[tuple(sorted((x, y)))]['br'] += 1
    pc = []
    for (x, y), v in vote.items():
        k, n = v.most_common(1)[0]
        if n >= 1: pc.append((x, y, k))
    nonroot = [c for c in prop if c != root]
    def topologies():
        opts = [[p for p in prop if p != c and ccf[p] + 1e-9 >= ccf[c]] for c in nonroot]
        for pick in itertools.product(*opts):
            pp = dict(zip(nonroot, pick)); ok = True
            for c in nonroot:   # acyclic: walk to root
                seen, z = set(), c
                while z != root:
                    if z in seen: ok = False; break
                    seen.add(z); z = pp[z]
                if not ok: break
            if not ok: continue
            kids = collections.defaultdict(float)
            for c, p in pp.items(): kids[p] += ccf[c]
            if all(kids[p] <= ccf[p] + TOL + 1e-9 for p in kids): yield pp
    def is_anc(pp, x, e):
        while e != root:
            e = pp[e]
            if e == x: return True
        return False
    T = list(topologies()); truth = {c: par[c] for c in nonroot}
    def ok(pp, x, y, k):
        if k == 'anc': return is_anc(pp, x, y)
        return not is_anc(pp, x, y) and not is_anc(pp, y, x)
    Tc = [pp for pp in T if all(ok(pp, x, y, k) for x, y, k in pc)]
    cons = pc
    print(f'{d.rstrip("/").split("/")[-1]}\t{len(prop)}\t{len(cons)}\t{len(T)}\t{len(Tc)}\t{int(truth in T)}\t{int(truth in Tc)}\t{sum(1 for _ in open(f"{d}/diplosim_pairs.tsv")) - 1}')
