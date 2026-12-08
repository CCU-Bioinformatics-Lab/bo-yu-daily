"""autoexp 2026-12-08 attempt 8: rerun the 12-07 vaf_reachability own-parameter sims with purity P (default 0.97)
and compare to the real total-VAF histograms with the same filter.  Writes only into OUT_DIR.
Usage: python3 autoexp/20261208/vaf_purity_trial.py OUT_DIR [PURITY] [N_SEEDS]"""
import csv, statistics as st, subprocess, sys
from pathlib import Path
ROOT = Path.cwd()
VR = ROOT / 'lab_report/sim_vs_real/2026-12-07_vaf_reachability'
sys.path.insert(0, str(VR))
import run_fit, compare  # noqa: E402
A1 = compare.A1
out, pur, n = Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else '0.97', int(sys.argv[3]) if len(sys.argv) > 3 else 50
rows = []
cols = ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2')
real = {'HG008': A1.real_table(A1.HG, cols + ('ref_unphased', 'alt_unphased'))['vaf'],
        'HCC1395': A1.real_table(A1.HCC, cols + ('ref_untagged', 'alt_untagged'))['vaf']}
for name, p in run_fit.SETS.items():
    for seed in range(1, n + 1):
        d = out / name / f's{seed}'
        d.mkdir(parents=True, exist_ok=True)
        cmd = [str(run_fit.DIPLOSIM), '--n-clones', '3', '--n-snv', '1000', '--coverage', str(p['coverage']),
               '--min-tumour-purity', pur, '--max-tumour-purity', pur,
               '--prop-truncal-snvs', str(p['truncal']), '--prop-pos-gained', str(p['gained']),
               '--prop-pos-lost', str(p['lost']), '--prop-pos-second-cna', str(p['second']),
               '--gain-events', 'gain_A,gain_B,gain_both', '--loss-events', ','.join(p['loss']),
               '--seed', str(seed), '--out', str(d)]
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    sv, rv = compare.sim_vaf(f'{out}/{name}/s*/diplosim.tsv'), real[name]
    frac = lambda xs, lo, hi: sum(lo <= x < hi for x in xs) / len(xs)
    rows.append([name, pur, len(sv), round(st.median(sv) - st.median(rv), 3), round(compare.ks(sv, rv), 3),
                 round(frac(rv, .85, .95), 4), round(frac(sv, .85, .95), 4), round(frac(rv, .95, 1.01), 4), round(frac(sv, .95, 1.01), 4)])
with open(out / 'compare.tsv', 'w') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['dataset', 'purity', 'n_sim', 'median_diff', 'ks_d', 'real_085_095', 'sim_085_095', 'real_095_1', 'sim_095_1'])
    w.writerows(rows)
print(open(out / 'compare.tsv').read())
