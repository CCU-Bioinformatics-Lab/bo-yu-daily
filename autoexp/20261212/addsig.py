#!/usr/bin/env python3
"""S1 (autoexp 20261212): add a 96-class mutation type per SNV from clone-specific signature weights.
Weights are data-derived (TRACERx421, Frankell 2023): trunk = clonal-mutation weights of one tumour; each subclone =
subclonal-mutation weights of one region of the same tumour (regions cycle if fewer than subclones). Tumour chosen by seed
among tumours with >= 2 regions. Profiles: COSMIC v3.2 SBS (GRCh37). NSCLC-only calibration -> opt-in, not a default.
usage: addsig.py <in_dir> <seed>   -> writes <in_dir>/data_hp_sig.tsv (data_hp + mut96) and <in_dir>/sig_truth.tsv"""
import csv, sys, numpy as np
I, seed = sys.argv[1], int(sys.argv[2]); D = '/bip8_disk/boyu114/autoexp_20261212_data/sig'
COS = '/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/extracted/figurecode/data/COSMIC_v3.2_SBS_GRCh37.txt'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
cos = tsv(COS); SIGS = ['SBS1', 'SBS2', 'SBS4', 'SBS5', 'SBS13', 'SBS17b', 'SBS92', 'SBS44']
S = np.array([[float(r[s]) for s in SIGS] for r in cos])  # 96 x L
cl = {r['tumour_id']: np.array([float(r.get(s, 0) or 0) for s in SIGS]) for r in tsv(f'{D}/clonal.tsv')}
reg = {}
for r in tsv(f'{D}/subclonal_region.tsv'):
    t = r['RegionID'].split(':')[0]; reg.setdefault(t, []).append(np.array([float(r.get(s, 0) or 0) for s in SIGS]))
tums = sorted(t for t in reg if t in cl and len(reg[t]) >= 2 and cl[t].sum() > 0 and all(v.sum() > 0 for v in reg[t]))
rng = np.random.default_rng(seed * 31 + 7); T = tums[rng.integers(len(tums))]
tt = tsv(f'{I}/truth_tree.tsv'); subs = [r['clone'] for r in tt if r['parent'] != 'root']
W = {r['clone']: cl[T] for r in tt if r['parent'] == 'root'}
for j, c in enumerate(subs): W[c] = reg[T][j % len(reg[T])]
W = {c: w / w.sum() for c, w in W.items()}
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
rows = tsv(f'{I}/data_hp.tsv'); keys = list(rows[0].keys())
with open(f'{I}/data_hp_sig.tsv', 'w') as f:
    f.write('\t'.join(keys + ['mut96']) + '\n')
    for r in rows:
        p = S @ W[tc[r['mutation_id']]]; p /= p.sum()
        f.write('\t'.join([r[k] for k in keys] + [str(int(rng.choice(96, p=p)))]) + '\n')
with open(f'{I}/sig_truth.tsv', 'w') as f:
    f.write('clone\ttumour\t' + '\t'.join(SIGS) + '\n')
    for c, w in W.items(): f.write(f'{c}\t{T}\t' + '\t'.join(f'{x:.3f}' for x in w) + '\n')
