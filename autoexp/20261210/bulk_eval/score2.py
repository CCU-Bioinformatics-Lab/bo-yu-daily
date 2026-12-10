#!/usr/bin/env python3
"""PROTOCOL addendum 4 scoring: B1' (hVAF > 0.8) per line and config, 3 seeds, plus leave-one-line-out."""
import os, sys, collections, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats
O = '/bip8_disk/boyu114/autoexp_20261210_data/simbulk2'
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
H = '/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'
LINES = ['HG008', 'HCC1395', 'H2009', 'HCC1937', 'H1437']; TUNE = LINES[:3]; HELD = LINES[3:]
cfgs = sys.argv[1:]
R = {l: stats.summarize(stats.read_real(H if l == 'HG008' else P + l + '.snv.tsv.gz'), 0.8) for l in LINES}
sc = {}
for c in cfgs:
    for l in LINES:
        v = [stats.ks(R[l]['trunk_hvaf'], stats.summarize(stats.read_sim(f'{O}/{l}_{c}_s{s}/diplosim.tsv'), 0.8)['trunk_hvaf']) for s in (1, 2, 3)]
        sc[(c, l)] = v
for c in cfgs:
    t = st.mean(st.mean(sc[(c, l)]) for l in TUNE); h = st.mean(st.mean(sc[(c, l)]) for l in HELD)
    hs = [st.mean(sc[(c, l)][i] for l in HELD) for i in range(3)]
    print(c, f'tune={t:.4f} held={h:.4f} held_seeds={"/".join(f"{x:.3f}" for x in hs)}', ' '.join(f'{l}:{st.mean(sc[(c, l)]):.3f}' for l in LINES))
print('LOLO:')
for l in LINES:
    others = [x for x in LINES if x != l]
    best = min(cfgs, key=lambda c: st.mean(st.mean(sc[(c, x)]) for x in others))
    print(f'  leave {l}: pick {best}  left-out {st.mean(sc[(best, l)]):.3f}  base {st.mean(sc[("base", l)]):.3f}')
