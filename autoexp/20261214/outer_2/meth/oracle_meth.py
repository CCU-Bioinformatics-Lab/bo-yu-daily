#!/usr/bin/env python3
"""outer_2 meth probe: true-parameter (oracle) exact ceiling with/without a per-SNV methylation statistic.
Per-SNV stat = cumulative edge shift of the SNV's clone + N(0, sd_i), sd_i^2 = SR^2 (1/na + 1/nr) + SS^2
(SR = per-read SD, SS = between-site SD after removing sampling; HG008 verify_meth/REPORT.md section 3).
Assignment: Hungarian with true cluster sizes; cost = -(binomial VAF loglik [+ Gaussian meth loglik]).
usage: oracle_meth.py <out_tsv>"""
import csv, sys, numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import binom
D = '/bip8_disk/boyu114/autoexp_20261214_data/tune/ontsdf'; E = 0.016
SETTINGS = {  # name: (p_edge, delta_mean, SR, SS)
    'ont_cal':   (0.2, 0.048, 0.105, 0.075),
    'pb_cal':    (0.2, 0.031, 0.076, 0.038),
    'ont_opt':   (1.0, 0.048, 0.105, 0.075),
    'ont_opt_nosite': (1.0, 0.048, 0.105, 0.0),   # extra: no between-site scatter
}
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))

def score(asg, tc, clones):
    """one-to-one majority exact; returns (exact, set of failing clones)"""
    fail = set(); clmaj = {}
    for k, c in enumerate(clones):
        idx = tc == k; got = asg[idx]
        if (got == k).sum() * 2 <= idx.sum(): fail.add(c)
        inc = tc[asg == k]
        clmaj[c] = np.bincount(inc, minlength=len(clones)).argmax() if len(inc) else -1
    distinct = len(set(clmaj.values())) == len(clones) and -1 not in clmaj.values()
    return (not fail and distinct), fail

out = open(sys.argv[1], 'w')
out.write('sample\tsetting\tK\tn_shift_edges\texact_vaf\texact_meth\tfail_vaf\tfail_meth\tsmall_near_big_fail_vaf\tsmall_near_big_fixed\n')
for s in range(3001, 3121):
    I = f'{D}/s{s}/in'
    tt = tsv(f'{I}/truth_tree.tsv'); clones = [r['clone'] for r in tt]
    par = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
    cid = {c: k for k, c in enumerate(clones)}
    tcl = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    rows = tsv(f'{I}/data_hp.tsv')
    alt = np.zeros(len(rows), int); dep = np.zeros(len(rows), int); half = np.zeros(len(rows), bool); tc = np.zeros(len(rows), int)
    na = np.zeros(len(rows)); nr = np.zeros(len(rows))
    for i, r in enumerate(rows):
        tc[i] = cid[tcl[r['mutation_id']]]
        if r['snv_hp'] in ('HP1', 'HP2'):
            h = r['snv_hp'][-1]; a, b = int(r['alt_hp' + h]), int(r['ref_hp' + h])
        else:
            a, b = int(r['alt_counts']), int(r['ref_counts']); half[i] = True
        alt[i], dep[i], na[i], nr[i] = a, a + b, a, b
    # VAF loglik per SNV x clone
    cc = np.array([ccf[c] for c in clones])
    p = cc[None, :] * (1 - E) + (1 - cc[None, :]) * E
    p = np.where(half[:, None], p / 2 + E / 2, p)
    LV = binom.logpmf(alt[:, None], dep[:, None], p)
    sizes = np.bincount(tc, minlength=len(clones))
    slot = np.repeat(np.arange(len(clones)), sizes)
    def assign(L):
        r_, c_ = linear_sum_assignment(-L[:, slot]); a = np.empty(len(rows), int); a[r_] = slot[c_]; return a
    ex_v, fail_v = score(assign(LV), tc, clones)
    # small-near-big: failing clone whose closest-CCF other clone is within 0.15 and has >= 2x its SNVs
    def snb(c):
        k = cid[c]; o = [j for j in range(len(clones)) if j != k]
        j = min(o, key=lambda j: abs(cc[j] - cc[k])); return abs(cc[j] - cc[k]) < 0.15 and sizes[j] >= 2 * sizes[k]
    snb_v = {c for c in fail_v if snb(c)}
    for si, (name, (pe, dm, SR, SS)) in enumerate(SETTINGS.items()):
        rng = np.random.default_rng(s * 101 + 7)  # same edge draws across settings with same p_edge
        sh = {}
        for c in sorted(clones, key=lambda c: -ccf[c]):  # parents before children (ccf ordering)
            if par[c] == 'root': sh[c] = 0.0; continue
            u = rng.random(); d = abs(rng.normal(dm, dm / 3))
            sh[c] = sh[par[c]] + (d if u < pe else 0.0)
        nshift = sum(1 for c in clones if par[c] != 'root' and sh[c] != sh[par[c]])
        mu = np.array([sh[c] for c in clones])
        ok = (na > 0) & (nr > 0)
        var = SR ** 2 * (1 / np.maximum(na, 1) + 1 / np.maximum(nr, 1)) + SS ** 2
        x = mu[tc] + rng.normal(0, 1, len(rows)) * np.sqrt(var)
        LM = np.where(ok[:, None], -0.5 * (x[:, None] - mu[None, :]) ** 2 / var[:, None], 0.0)
        ex_m, fail_m = score(assign(LV + LM), tc, clones)
        fixed = len([c for c in snb_v if c not in fail_m])
        out.write(f's{s}\t{name}\t{len(clones)}\t{nshift}\t{int(ex_v)}\t{int(ex_m)}\t{",".join(sorted(fail_v))}\t{",".join(sorted(fail_m))}\t{len(snb_v)}\t{fixed}\n')
    out.flush()
