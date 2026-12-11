#!/usr/bin/env python3
"""Random design trees with segment-level CN events (autoexp 20261211c, SURPRISES 4).
diplosim's random mode ties the removed haplotype to the SNV's haplotype (per-position CONIPHER events); --design events
span N positions whose SNVs sit on either haplotype (like real CN segments). This writes a random tree in --design format:
- n clones (3 or 5), trunk CCF 1.0; each new clone picks a random existing parent with free CCF >= 0.12 and takes
  CCF ~ U(0.1, free) (sum rule kept); 1000 SNVs, trunk 600, the rest split Dirichlet(2) (>= 15 each).
- truncal CN events: 2-4 events (gain_A/gain_B/gain_both/loss_A/loss_B/cnloh_A/cnloh_B) of 30-80 positions on the trunk;
- subclonal CN events: each non-trunk clone gets 0-2 events (same types) of 30-100 positions.
- WGD: with probability PWGD (default 0) on the trunk.
usage: gen_design.py SEED N_CLONES OUT [PWGD] [TOPO]
TOPO (T8): random (default) | chain (parent = most recently added clone with free CCF >= 0.12; child CCF ~ U(0.55, 0.85) x parent free) | branch (parent = trunk while free >= 0.12,
else the node with most free CCF)."""
import sys
import numpy as np
seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
pw = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
topo = sys.argv[5] if len(sys.argv) > 5 else 'random'
rng = np.random.default_rng(seed * 7 + 13)
EV = ['gain_A', 'gain_B', 'gain_both', 'loss_A', 'loss_B', 'cnloh_A', 'cnloh_B']
while True:
    ccf, par = {'C1': 1.0}, {'C1': 'root'}; kids = {'C1': 0.0}; ok = True
    for i in range(2, n + 1):
        cand = [c for c in ccf if ccf[c] - kids[c] >= 0.12]
        if not cand: ok = False; break
        if topo == 'chain': p = cand[-1]
        elif topo == 'branch': p = 'C1' if 'C1' in cand else max(cand, key=lambda c: ccf[c] - kids[c])
        else: p = cand[rng.integers(len(cand))]
        free = ccf[p] - kids[p]
        c = round(float(rng.uniform(0.55 * free, 0.85 * free) if topo == 'chain' else rng.uniform(0.1, free)), 3); name = f'C{i}'
        ccf[name], par[name], kids[name] = c, p, 0.0; kids[p] += c
    if ok: break
w = rng.dirichlet([2.0] * (n - 1)); sub = np.maximum(15, np.round(w * 400)).astype(int); sub[-1] = 400 - sub[:-1].sum()
if sub[-1] < 15: sub = np.full(n - 1, 400 // (n - 1)); sub[-1] = 400 - sub[:-1].sum()
nsnv = {'C1': 600, **{f'C{i}': int(sub[i - 2]) for i in range(2, n + 1)}}
ev = [('C1', EV[rng.integers(7)], int(rng.integers(30, 81))) for _ in range(int(rng.integers(2, 5)))]
for c in ccf:
    if c == 'C1': continue
    ev += [(c, EV[rng.integers(7)], int(rng.integers(30, 101))) for _ in range(int(rng.integers(0, 3)))]
while sum(e[2] for e in ev) > 900: ev.pop()
with open(out, 'w') as f:
    f.write(f'# gen_design.py seed {seed} n {n} pwgd {pw} topo {topo}\n')
    for c in ccf: f.write(f'clone\t{c}\t{par[c]}\t{ccf[c]}\t{nsnv[c]}\n')
    if rng.random() < pw: f.write('wgd\tC1\n')
    for c, e, k in ev: f.write(f'event\t{c}\t{e}\t{k}\n')
