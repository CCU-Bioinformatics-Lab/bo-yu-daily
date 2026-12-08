"""VAF reachability, step 2 (user 2026-12-07: 繼續改看看，演化樹部分不用固定，看能不能產生接近的 VAF 直方圖，
順便看生出來的演化樹設定).  This is deliberate fitting to each cell line (Q2): it answers "can diplosim
produce it", never "is diplosim realistic".

Grid per cell line (CN state proportions stay at the measured values of run_fit.py):
  n_clones 2,3,4,5,6,8 x prop_truncal_snvs 0.5..0.95 x purity 0.93..1.0 (x prop_pos_second_cna for HCC1395),
  20 seeds per setting, depth = real median.  Score = KS distance between the pooled simulated total VAF
  (>= 3 alt reads) and the real one.  Best setting: also per-seed KS; the best single seed's tree files are kept.
Usage (repo root): python3 lab_report/sim_vs_real/2026-12-07_vaf_reachability/search.py WORK_DIR
Writes search.tsv, best_trees/ next to this script.
"""
import csv
import itertools
import shutil
import statistics as st
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / '2026-12-07_a1_cn_hp_layer'))
import stats as A1  # noqa: E402
from compare import ks  # noqa: E402
from run_fit import DIPLOSIM, SETS  # noqa: E402

N_SEEDS = 20
GRID = dict(n_clones=[2, 3, 4, 5, 6, 8], truncal=[0.5, 0.6, 0.7, 0.8, 0.9, 0.95],
            purity=[0.93, 0.95, 0.97, 0.99, 1.0])
SECOND = {'HG008': [0.0], 'HCC1395': [0.0, 0.25, 0.5, 0.75, 1.0]}


def one(args):
    name, nc, tr, pu, sec, seed, keep = args
    p = SETS[name]
    d = Path(tempfile.mkdtemp(dir=WORK))
    cmd = [str(DIPLOSIM), '--n-clones', str(nc), '--n-snv', '1000', '--coverage', str(p['coverage']),
           '--min-tumour-purity', str(pu), '--max-tumour-purity', str(pu), '--prop-truncal-snvs', str(tr),
           '--prop-pos-gained', str(p['gained']), '--prop-pos-lost', str(p['lost']), '--prop-pos-second-cna', str(sec),
           '--gain-events', 'gain_A,gain_B,gain_both', '--loss-events', ','.join(p['loss']),
           '--seed', str(seed), '--out', str(d)]
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    vaf = []
    if r.returncode == 0:
        for row in csv.DictReader(open(d / 'diplosim.tsv'), delimiter='\t'):
            a, dp = int(row['VAR_COUNT']), int(row['DEPTH'])
            if a >= A1.MIN_ALT:
                vaf.append(a / dp)
    if keep and vaf:
        return (name, nc, tr, pu, sec, seed), vaf, str(d)
    shutil.rmtree(d, ignore_errors=True)
    return (name, nc, tr, pu, sec, seed), vaf, None


def main():
    global WORK
    WORK = Path(sys.argv[1])
    WORK.mkdir(parents=True, exist_ok=True)
    cols = ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2')
    real = {'HG008': A1.real_table(A1.HG, cols + ('ref_unphased', 'alt_unphased'))['vaf'],
            'HCC1395': A1.real_table(A1.HCC, cols + ('ref_untagged', 'alt_untagged'))['vaf']}
    jobs = [(n, nc, tr, pu, sec, s, False) for n in real
            for nc, tr, pu in itertools.product(GRID['n_clones'], GRID['truncal'], GRID['purity'])
            for sec in SECOND[n] for s in range(1, N_SEEDS + 1)]
    pooled = {}
    with ProcessPoolExecutor(48) as ex:
        for key, vaf, _ in ex.map(one, jobs, chunksize=50):
            pooled.setdefault(key[:5], []).extend(vaf)
    rows = []
    for key, v in pooled.items():
        if v:
            rv = real[key[0]]
            rows.append([*key, len(v), round(st.median(v) - st.median(rv), 3), round(ks(v, rv), 4)])
    rows.sort(key=lambda r: (r[0], r[-1]))
    with open(HERE / 'search.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['dataset', 'n_clones', 'prop_truncal', 'purity', 'second_cna', 'n_sim', 'median_diff', 'ks_d'])
        w.writerows(rows)
    out = HERE / 'best_trees'
    shutil.rmtree(out, ignore_errors=True)
    for name in real:
        best = next(r for r in rows if r[0] == name)
        jobs = [(name, *best[1:5], s, True) for s in range(1, N_SEEDS + 1)]
        with ProcessPoolExecutor(20) as ex:
            res = list(ex.map(one, jobs))
        per = sorted((ks(v, real[name]), k[5], d) for k, v, d in res if v)
        print(name, 'best setting', best, 'per-seed KS min/median/max',
              round(per[0][0], 3), round(st.median(x[0] for x in per), 3), round(per[-1][0], 3))
        ksd, seed, d = per[0]
        dst = out / f'{name}_seed{seed}_ks{ksd:.3f}'
        dst.mkdir(parents=True)
        for f in ('diplosim_treeedges.tsv', 'diplosim_cloneprops.tsv', 'diplosim_info.tsv', 'diplosim.tsv'):
            shutil.copy(Path(d) / f, dst / f)
        for _, _, dd in res:
            shutil.rmtree(dd, ignore_errors=True)
    for name in real:
        print(name, 'top 5:')
        for r in [r for r in rows if r[0] == name][:5]:
            print('  ', r)


if __name__ == '__main__':
    main()
