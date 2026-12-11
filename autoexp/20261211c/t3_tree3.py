#!/usr/bin/env python3
"""T3 v3 (autoexp 20261211c, after verify_1): = v2 plus (a) comb_exp = expected correctness of the combined rule when the
haploclone tree is not among the best set and ties are broken at random (truth_in_best / |best|) -- removes the best[0]
enumeration-order bias; (b) env DUMB=1: read-free control, every (X, E) with X SNVs in E's segment -> "not ancestor";
env NOCONS=1: no constraints.
T3 v2 (autoexp 20261211c): = t3_tree.py plus (a) event population chosen with the baseline state (most common
clonal state by SNV count): if state b == baseline the event happened in the a-population (share 1 - phi), else in b;
(b) optional haploclone MAP tree (map.tsv + map.nwk): reports hc_ok and comb_ok (combined rule: haploclone tree if it
satisfies the most constraints, else the first tree of the best set). Extra args: [MAP_TSV MAP_NWK]
T3 (autoexp 20261211c): pick the tree shape with read-derived CN-ancestry constraints (data, not truth).
1. Cluster CCFs: ML on SNVs in clonal segments (seg_phi = 0); top cluster = trunk (CCF 1, any multiplicity); others m = 1.
2. For each subclonal segment state with a copy removal on hap h (seg_b_h < seg_a_h; event clone E share = seg_phi) and
   each cluster X != E-cluster (E-cluster = cluster with CCF closest to seg_phi, within 0.1):
     anc     : alt ~ t*(ccf_X - phi_s*(1 - m_b))/D, m_b uniform on {0, .., min(1, b_h)}
     not-anc : alt ~ t*ccf_X/D
   MODE HP  : only SNVs with snv_hp == h, per-hap reads, D = t*(a_h(1-phi)+b_h phi)+(1-t)
   MODE NOHP: all SNVs, total reads, hap unknown -> anc = 0.5 anc_h + 0.5 not-anc; D = total copies
   LLR summed over the SNVs; |LLR| > THR -> constraint (X anc E) / (X not-anc E).
3. Enumerate topologies over clusters (parent CCF >= child CCF - TOL; children CCF sum <= parent + TOL); keep those
   satisfying the most constraints.
Output one line: seed n_clusters one2one n_cons n_cons_true topo_sum topo_best truth_in_sum truth_in_best
usage: t3_tree.py data_hp.tsv clusters.tsv IN_DIR MODE(HP|NOHP) SEED"""
import csv, sys, math, itertools, collections
import numpy as np
from scipy.stats import binom
dp, cf, I, MODE, SEED = sys.argv[1:6]; MAPT, MAPN = (sys.argv[6], sys.argv[7]) if len(sys.argv) > 7 else (None, None)
THR, TOL = 3.0, 0.05
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
R = tsv(dp); cl = {r['mutation_id']: r['cluster_id'] for r in tsv(cf)}
R = [r for r in R if r['mutation_id'] in cl]
t = float(R[0]['tumour_content']); G = np.linspace(0.01, 1.0, 100)
def obs(r, hp):
    if hp and r['snv_hp'] in ('HP1', 'HP2'):
        h = r['snv_hp'][-1]; x = int(r['alt_hp' + h]); d = x + int(r['ref_hp' + h]); return h, x, d
    return None, int(r['alt_counts']), int(r['alt_counts']) + int(r['ref_counts'])
# 1. CCFs
byc = collections.defaultdict(list)
for r in R: byc[cl[r['mutation_id']]].append(r)
def ccf_fit(rows, mfree):
    ll = np.zeros(len(G)); n = 0
    for r in rows:
        if float(r['seg_phi']) > 0: continue
        h, x, d = obs(r, MODE == 'HP')
        if d == 0: continue
        if h: a = int(r['seg_a' + h]); D = t * a + (1 - t); mmax = a
        else:
            a = int(r['seg_a1']) + int(r['seg_a2']); D = t * a + 2 * (1 - t); mmax = max(int(r['seg_a1']), int(r['seg_a2']))
        ms = range(1, max(1, mmax) + 1) if mfree else [1]
        L = np.logaddexp.reduce([binom.logpmf(x, d, np.clip(t * G * m / D, 1e-6, 1 - 1e-6)) for m in ms], axis=0)
        ll += L; n += 1
    return (G[ll.argmax()] if n else float('nan')), n
free = {c: ccf_fit(v, True)[0] for c, v in byc.items()}
top = max(free, key=lambda c: (free[c] if free[c] == free[c] else -1, len(byc[c])))
ccf = {c: (1.0 if c == top else ccf_fit(v, False)[0]) for c, v in byc.items()}
for c in ccf:
    if ccf[c] != ccf[c]: ccf[c] = 0.5   # no clonal-segment SNVs: uninformative
# 2. constraints
cons = collections.defaultdict(float); NS = collections.Counter()
segs = collections.defaultdict(list)
for r in R: segs[(r['seg_a1'], r['seg_a2'], r['seg_b1'], r['seg_b2'], r['seg_phi'])].append(r)
cnt_state = collections.Counter()
for k, rows in segs.items():
    if float(k[4]) == 0: cnt_state[(k[0], k[1])] += len(rows)
base = cnt_state.most_common(1)[0][0] if cnt_state else None
for k, rows in segs.items():
    ph = float(k[4])
    if ph <= 0: continue
    evb = (k[2], k[3]) != base           # event in the b population (share ph) unless b is the baseline state
    pe = ph if evb else 1 - ph
    for h in '12':
        a_h, b_h = int(k[0 if h == '1' else 1]), int(k[2 if h == '1' else 3])
        e_h, o_h = (b_h, a_h) if evb else (a_h, b_h)
        if e_h >= o_h: continue          # no copy removal in the event population on this hap
        others = [c for c in ccf if c != top]
        if not others: continue
        E = min(others, key=lambda c: abs(ccf[c] - pe))
        if abs(ccf[E] - pe) > 0.1: continue
        for X in ccf:
            if X == E or X == top or ccf[X] < pe - TOL: continue
            llr = 0.0
            for r in rows:
                if cl[r['mutation_id']] != X: continue
                hh, x, d = obs(r, MODE == 'HP')
                if d == 0: continue
                if MODE == 'HP':
                    if hh != h: continue
                    D = t * (a_h * (1 - ph) + b_h * ph) + (1 - t)
                else:
                    A = int(k[0]) + int(k[1]); B = int(k[2]) + int(k[3]); D = t * (A * (1 - ph) + B * ph) + 2 * (1 - t)
                pn = min(1 - 1e-6, max(1e-6, t * ccf[X] / D))
                pa = [min(1 - 1e-6, max(1e-6, t * (ccf[X] - pe * (1 - mb)) / D)) for mb in range(0, min(1, e_h) + 1)]
                la = np.logaddexp.reduce([binom.logpmf(x, d, p) for p in pa]) - math.log(len(pa))
                if MODE == 'NOHP': la = np.logaddexp(la, binom.logpmf(x, d, pn)) - math.log(2)
                llr += la - binom.logpmf(x, d, pn); NS[(X, E)] += 1
            cons[(X, E)] += llr
C = [(X, E, v > 0) for (X, E), v in cons.items() if abs(v) > THR]
import os
if os.environ.get('DUMB'): C = [(X, E, False) for (X, E) in cons if NS[(X, E)] > 0]
if os.environ.get('NOCONS'): C = []
# 3. topologies
nodes = list(ccf); nonroot = [c for c in nodes if c != top]
def topos():
    opts = [[p for p in nodes if p != c and ccf[p] >= ccf[c] - TOL] for c in nonroot]
    for pick in itertools.product(*opts):
        pp = dict(zip(nonroot, pick)); ok = True
        for c in nonroot:
            seen, z = set(), c
            while z != top:
                if z in seen: ok = False; break
                seen.add(z); z = pp[z]
            if not ok: break
        if not ok: continue
        kids = collections.defaultdict(float)
        for c, p in pp.items(): kids[p] += ccf[c]
        if all(kids[p] <= ccf[p] + TOL for p in kids): yield pp
def isanc(pp, x, e):
    while e != top:
        e = pp[e]
        if e == x: return True
    return False
T = list(topos())
sc = [sum(isanc(pp, x, e) == a for x, e, a in C) for pp in T]
best = [pp for pp, s in zip(T, sc) if s == max(sc)] if T else []
# truth in cluster terms (only meaningful when one-to-one)
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
tp = {r['clone']: r['parent'] for r in tsv(f'{I}/truth_tree.tsv')}
maj = {c: collections.Counter(tc[r['mutation_id']] for r in v if r['mutation_id'] in tc).most_common(1)[0][0] for c, v in byc.items()}
bt = collections.defaultdict(collections.Counter)
for m, c in cl.items():
    if m in tc: bt[tc[m]][c] += 1
tmaj = [x.most_common(1)[0][0] for x in bt.values()]
o2o = len(set(maj.values())) == len(maj) == len(bt) and len(set(tmaj)) == len(tmaj)   # = strict.py one2one
inv = {v: k for k, v in maj.items()}
truth = {c: inv.get(tp[maj[c]], 'X') for c in nonroot} if o2o and tp.get(maj[top]) == 'root' else None
ncons_true = sum(truth is not None and isanc(truth, x, e) == a for x, e, a in C) if truth else -1
hc_ok = comb_ok = -1; comb_exp = -1.0
if MAPT and truth is not None:
    import re
    mt = tsv(MAPT); c2k = collections.Counter((r['clone_id'], r['cluster_id']) for r in mt)
    k_of = {}
    for (ci, ki), n in c2k.most_common():
        k_of.setdefault(ci, ki)
    nw = open(MAPN).read().strip().rstrip(';')
    hp_par, stack, tok = {}, [], ''
    # newick "(children)label": parse into parent map by recursion over the string
    def parse(i, parent):
        kids = []
        if nw[i] == '(':
            i += 1
            while True:
                i, lab = parse(i, None); kids.append(lab)
                if nw[i] == ',': i += 1; continue
                if nw[i] == ')': i += 1; break
        j = i
        while j < len(nw) and nw[j] not in ',()': j += 1
        lab = nw[i:j]
        for kd in kids: hp_par[kd] = lab
        return j, lab
    parse(0, None)
    hct = {k_of.get(c): k_of.get(p) for c, p in hp_par.items() if p != 'root' and c in k_of}
    hct = {c: (p if p is not None else top) for c, p in hct.items() if c is not None and c != top}
    hc_ok = int(all(hct.get(c) == truth[c] for c in nonroot))
    hsc = sum(isanc(hct, x, e) == a for x, e, a in C) if all(c in hct for c in nonroot) else -1
    pick = hct if T and hsc == max(sc) else (best[0] if best else hct)
    comb_ok = int(all(pick.get(c) == truth[c] for c in nonroot))
    comb_exp = float(hc_ok) if (not T or hsc == max(sc)) else (sum(pp == truth for pp in best) / len(best) if best else float(hc_ok))
print(f'{SEED}\t{len(nodes)}\t{int(o2o)}\t{len(C)}\t{ncons_true}\t{len(T)}\t{len(best)}\t{int(truth in T) if truth else -1}\t{int(truth in best) if truth else -1}\t{hc_ok}\t{comb_ok}\t{comb_exp:.3f}')
