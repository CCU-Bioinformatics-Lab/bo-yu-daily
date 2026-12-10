"""B2: trunk hVAF summary (balanced, hVAF > 0.8) of real tables, plus B1' of the existing per-line sims (base, mt_f0.2)
scored against the HG008 rebuilt table. usage: compare_tables.py"""
import sys, statistics as st
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval'); import stats
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'; Q = '/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/'
H = '/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'
T = {'HG008_old': H, 'HG008_new': Q + 'HG008.snv.tsv.gz', 'COLO829': Q + 'COLO829.snv.tsv.gz'}
T.update({l: P + l + '.snv.tsv.gz' for l in ['HCC1395', 'H2009', 'HCC1937', 'H1437', 'HCC1954']})
S = {}
for k, p in T.items():
    s = stats.summarize(stats.read_real(p), 0.8); S[k] = s
    t = sorted(s['trunk_hvaf'])
    print(f"{k:10s} n_bal={s['n_bal']:6d} n_trunk={len(t):6d} leak={s['leak']:.4f} frac_eq1={s['frac_eq1']:.3f} q10={t[len(t)//10]:.3f} "
          f"alt_purity={s['alt_purity']:.4f} hp_depth_med={s['hp_depth_med']}")
O = '/bip8_disk/boyu114/autoexp_20261210_data/simbulk2'
for c in ('base', 'mt_f0.2'):
    for k in ('HG008_old', 'HG008_new'):
        v = [stats.ks(S[k]['trunk_hvaf'], stats.summarize(stats.read_sim(f'{O}/HG008_{c}_s{s}/diplosim.tsv'), 0.8)['trunk_hvaf']) for s in (1, 2, 3)]
        print(f"B1' {c} vs {k}: {st.mean(v):.3f}")
