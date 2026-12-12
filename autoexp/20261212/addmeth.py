#!/usr/bin/env python3
"""M1 (autoexp 20261212, SURPRISES 1): per-SNV read-level methylation statistic from clone-specific methylation shifts.
Model (parameters from HG008, explore/REPORT.md + verify_meth): each clone c has a cell methylation shift
delta_c = delta_parent + N(0, SC) (trunk 0, normal cells 0). Alt reads of an SNV in clone c come from cells of c's
subtree (exclusive-CCF weighted); same-HP ref reads from all other cells (other tumour cells + normal, by purity).
Per-SNV d = mean(alt reads) - mean(ref reads) ~ N(mu_alt - mu_ref, SR^2 (1/na + 1/nr) + SS^2).
usage: addmeth.py <in_dir> <seed> [SC SR SS [PNEW]] -> <in_dir>/data_hp_meth.tsv (+ dmeth, vmeth), meth_truth.tsv"""
import csv, sys, numpy as np
I, seed = sys.argv[1], int(sys.argv[2])
SC, SR, SS = (float(x) for x in sys.argv[3:6]) if len(sys.argv) > 5 else (0.045, 0.15, 0.02)
PNEW = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0  # X1/SURPRISES 4: prob. a subclone gets a NEW shift; else inherits parent's exactly
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rng = np.random.default_rng(seed * 17 + 3)
tt = tsv(f'{I}/truth_tree.tsv'); par = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
order = sorted(par, key=lambda c: -ccf[c]); dl = {}
for c in order:
    z = rng.normal(0, SC); u = rng.random()
    dl[c] = 0.0 if par[c] == 'root' else dl[par[c]] + (z if u < PNEW else 0.0)
kids = {c: [k for k in par if par[k] == c] for c in par}
exc = {c: ccf[c] - sum(ccf[k] for k in kids[c]) for c in par}
def sub(c): return [c] + [x for k in kids[c] for x in sub(k)]
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
rows = tsv(f'{I}/data_hp.tsv'); keys = list(rows[0].keys())
mu = {}
for c in par:
    S = set(sub(c)); ws = sum(exc[x] for x in S)
    ma = sum(exc[x] * dl[x] for x in S) / ws if ws > 0 else 0.0
    mu[c] = ma
with open(f'{I}/data_hp_meth.tsv', 'w') as f:
    f.write('\t'.join(keys + ['dmeth', 'vmeth']) + '\n')
    for r in rows:
        c = tc[r['mutation_id']]; t = float(r['tumour_content']); S = set(sub(c))
        oth = [x for x in par if x not in S]; wo = sum(exc[x] for x in oth) * t + (1 - t)
        mref = sum(exc[x] * dl[x] for x in oth) * t / wo
        h = r['snv_hp'][-1] if r['snv_hp'] in ('HP1', 'HP2') else None
        na = int(r[f'alt_hp{h}']) if h else int(r['alt_counts']); nr = int(r[f'ref_hp{h}']) if h else int(r['ref_counts'])
        if na == 0 or nr == 0: d, v = 'NA', 'NA'
        else:
            v = SR ** 2 * (1 / na + 1 / nr) + SS ** 2; d = rng.normal(mu[c] - mref, np.sqrt(v)); d, v = f'{d:.5f}', f'{v:.6f}'
        f.write('\t'.join([r[k] for k in keys] + [d, v]) + '\n')
with open(f'{I}/meth_truth.tsv', 'w') as f:
    f.write('clone\tdelta\tmu_alt\n')
    for c in par: f.write(f'{c}\t{dl[c]:.4f}\t{mu[c]:.4f}\n')
