"""Run diplosim with HG008 1+1 parameters (200 seeds) and compare bulk counts with the HG008 strict set.

Rules are fixed in README.md before running. Usage (from repo root):
  python3 lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/run_compare.py lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim
Writes per_sim.tsv, summary.tsv, ks_null.tsv, compare.png. Simulation runs go to OUT/sims/ (not committed).
Optional 2nd argument PURITY (e.g. 0.96): min = max purity = PURITY, everything written to OUT/purityPURITY/.
"""
import csv
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp

DIPLOSIM = 'diplosim/target/release/diplosim'
PARAMS = ['--n-clones', '4', '--n-snv', '4000', '--prop-truncal-snvs', '0.98', '--coverage', '56',
          '--min-tumour-purity', '1.0', '--max-tumour-purity', '1.0', '--prop-snv-on-b', '0.5']
N_RUNS = 200  # seeds 1, 2, ... ; a seed where diplosim stops on a duplicate CHR/POS is skipped and logged
MIN_ALT, MIN_VAF = 3, 0.07


def metrics(alt, dep):
    alt, dep = np.asarray(alt), np.asarray(dep)
    keep = (alt >= MIN_ALT) & (alt / dep >= MIN_VAF)
    alt, dep = alt[keep], dep[keep]
    vaf = alt / dep
    peak = vaf[(vaf >= 0.3) & (vaf <= 0.7)]
    return {'n_detected': int(keep.sum()), 'vaf_median': float(np.median(vaf)), 'peak_sd': float(peak.std()),
            'low_vaf': float((vaf < 0.2).mean()), 'depth_vmr': float(dep.var() / dep.mean()),
            'depth_mean': float(dep.mean())}, vaf


def run_sim(seed, root):
    out = root / f'seed{seed}'
    if not (out / 'diplosim.tsv').exists():
        r = subprocess.run([DIPLOSIM, *PARAMS, '--seed', str(seed), '--out', str(out)],
                           stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if r.returncode:
            return None, r.stderr.strip()
    rows = list(csv.DictReader(open(out / 'diplosim.tsv'), delimiter='\t'))
    alt = [int(r['VAR_COUNT']) for r in rows]
    dep = [int(r['DEPTH']) for r in rows]
    n_clones = sum(1 for r in csv.DictReader(open(out / 'diplosim_cloneprops.tsv'), delimiter='\t')
                   if r['Is_Normal'] == 'No')
    hp2 = sum(r['ALLELE'] == 'B' for r in rows) / len(rows)
    m, vaf = metrics(alt, dep)
    return {'seed': seed, 'n_clones': n_clones, 'hp2_share': hp2, **m}, vaf


def pct(sims, x):
    sims = np.asarray(sims)
    return 100 * ((sims < x).sum() + 0.5 * (sims == x).sum()) / len(sims)


def main():
    out = Path(sys.argv[1])
    dst = out
    if len(sys.argv) > 2:
        pur = sys.argv[2]
        for flag in ('--min-tumour-purity', '--max-tumour-purity'):
            PARAMS[PARAMS.index(flag) + 1] = pur
        dst = out / f'purity{pur}'
    root = dst / 'sims'
    root.mkdir(parents=True, exist_ok=True)
    hg = list(csv.DictReader(open(out / 'hg008_strict.tsv'), delimiter='\t'))
    hg_m, hg_vaf = metrics([int(r['alt_counts']) for r in hg],
                           [int(r['ref_counts']) + int(r['alt_counts']) for r in hg])
    hg_m['hp2_share'] = sum(r['snv_hp'] == 'HP2' for r in hg) / sum(r['snv_hp'] in ('HP1', 'HP2') for r in hg)
    res, vafs, skipped, s = [], [], [], 0
    while len(res) < N_RUNS:
        s += 1
        m, v = run_sim(s, root)
        if m is None:
            skipped.append((s, v))
            continue
        m['ks_vs_hg008'] = float(ks_2samp(hg_vaf, v).statistic)
        res.append(m)
        vafs.append(v)
    null = [float(ks_2samp(vafs[i], vafs[(i + 1) % len(vafs)]).statistic) for i in range(len(vafs))]
    with open(dst / 'skipped_seeds.tsv', 'w') as fh:
        fh.write('seed\terror\n' + ''.join(f'{a}\t{b}\n' for a, b in skipped))
    print('skipped seeds:', [a for a, _ in skipped])
    cols = list(res[0])
    with open(dst / 'per_sim.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t')
        w.writeheader()
        w.writerows(res)
    with open(dst / 'ks_null.tsv', 'w') as fh:
        fh.write('pair\tks\n' + ''.join(f'{i}-{(i + 1) % len(vafs)}\t{k}\n' for i, k in enumerate(null)))
    lines = []
    for k in ('vaf_median', 'peak_sd', 'low_vaf', 'depth_vmr'):
        sims = [r[k] for r in res]
        p5, p50, p95 = np.percentile(sims, [5, 50, 95])
        p = pct(sims, hg_m[k])
        lines.append((k, hg_m[k], p5, p50, p95, p, 'close' if 5 <= p <= 95 else 'outside'))
    ks_med, null95 = float(np.median([r['ks_vs_hg008'] for r in res])), float(np.percentile(null, 95))
    lines.append(('ks', ks_med, *np.percentile(null, [5, 50, 95]), pct(null, ks_med),
                  'close' if ks_med <= null95 else 'outside'))
    for k in ('n_clones', 'depth_mean', 'hp2_share', 'n_detected'):
        sims = [r[k] for r in res]
        lines.append((k, hg_m.get(k, float('nan')), *np.percentile(sims, [5, 50, 95]), float('nan'), 'check_only'))
    with open(dst / 'summary.tsv', 'w') as fh:
        fh.write('metric\thg008\tsim_p5\tsim_p50\tsim_p95\thg008_percentile\tverdict\n')
        for ln in lines:
            fh.write('\t'.join(str(round(x, 4)) if isinstance(x, float) else str(x) for x in ln) + '\n')
    print(open(dst / 'summary.tsv').read())
    print('n_clones values:', sorted({r['n_clones'] for r in res}))
    plot(dst, hg_m, hg_vaf, res, vafs, null)


def plot(out, hg_m, hg_vaf, res, vafs, null):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(13, 7.5))
    bins = np.linspace(0, 1, 51)
    a = ax[0, 0]
    for v in vafs[:30]:
        a.hist(v, bins, density=True, histtype='step', color='#9AA3AE', alpha=0.5, lw=0.8)
    a.hist(hg_vaf, bins, density=True, histtype='step', color='#D23A2E', lw=2)
    a.set_title('VAF: HG008 (red) vs 30 sims (grey)')
    a.set_xlabel('VAF')
    panels = [('vaf_median', 'VAF median'), ('peak_sd', 'peak SD (VAF 0.3-0.7)'),
              ('low_vaf', 'fraction VAF < 0.2'), ('depth_vmr', 'depth VMR')]
    for a, (k, t) in zip([ax[0, 1], ax[0, 2], ax[1, 0], ax[1, 1]], panels):
        a.hist([r[k] for r in res], 30, color='#9AA3AE')
        a.axvline(hg_m[k], color='#D23A2E', lw=2)
        a.set_title(f'{t}: HG008 {hg_m[k]:.4g}')
    a = ax[1, 2]
    a.hist(null, 30, color='#9AA3AE', alpha=0.7, label='sim vs sim')
    a.hist([r['ks_vs_hg008'] for r in res], 30, color='#D23A2E', alpha=0.7, label='HG008 vs sim')
    a.set_title('KS distance')
    a.legend()
    fig.suptitle(f'diplosim (4 clones, 4,000 SNV, truncal 0.98, depth 56, purity {PARAMS[PARAMS.index("--min-tumour-purity") + 1]}; 200 seeds) vs HG008 strict 1+1 (3,381 SNV)')
    fig.tight_layout()
    fig.savefig(out / 'compare.png', dpi=130)


if __name__ == '__main__':
    main()
