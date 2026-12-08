"""VAF reachability (2026-12-07): can diplosim, with each cell line's own measured parameters, produce a
total-VAF histogram like the real one?  This is a capability test, not evidence of realism (parameters come
from the same cell line it is compared to, Q2).  Parameters are set once from measurements; no tuning.

Usage (repo root): python3 lab_report/sim_vs_real/2026-12-07_vaf_reachability/run_fit.py SIM_DIR [N_SEEDS]
Then: python3 lab_report/sim_vs_real/2026-12-07_vaf_reachability/compare.py SIM_DIR
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
DIPLOSIM = ROOT / 'diplosim/target/release/diplosim'

# See README "參數" for sources.  loss lists are weighted by repetition; A and B equally (the lost HP is the
# SNV's HP half of the time).
SETS = {
    'HG008': dict(truncal=0.64, gained=0.019, lost=0.547, second=0.0, coverage=43,
                  loss=['loss_A'] * 16 + ['loss_B'] * 16 + ['cnloh_A', 'cnloh_B']),
    'HCC1395': dict(truncal=0.75, gained=0.41, lost=0.563, second=0.75, coverage=52,
                    loss=['loss_A', 'loss_B'] + ['cnloh_A'] * 19 + ['cnloh_B'] * 19),
}


def run(out, name, p, seed):
    d = out / name / f's{seed}'
    if (d / 'diplosim.tsv').exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    cmd = [str(DIPLOSIM), '--n-clones', '3', '--n-snv', '1000', '--coverage', str(p['coverage']),
           '--min-tumour-purity', '1', '--max-tumour-purity', '1',
           '--prop-truncal-snvs', str(p['truncal']),
           '--prop-pos-gained', str(p['gained']), '--prop-pos-lost', str(p['lost']),
           '--prop-pos-second-cna', str(p['second']),
           '--gain-events', 'gain_A,gain_B,gain_both', '--loss-events', ','.join(p['loss']),
           '--seed', str(seed), '--out', str(d)]
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode:  # e.g. a duplicate CHR/POS draw (CONIPHER asserts here too); skip the seed
        print(f'{name} seed {seed} skipped: {r.stderr.strip()[:120]}')


if __name__ == '__main__':
    out = Path(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    for name, p in SETS.items():
        for seed in range(1, n + 1):
            run(out, name, p, seed)
    print('done', n)
