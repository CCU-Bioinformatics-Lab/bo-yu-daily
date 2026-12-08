"""Compare total-VAF histograms: real cell line vs diplosim with (a) its own parameters (run_fit.py) and
(b) the A1 shared parameters (../2026-12-07_a1_cn_hp_layer).  Pre-set rule: 像 = |median diff| <= 0.05 and
KS D <= 0.10.  Same SNV filter for all: >= 3 alt reads (real data also needs the SNV on one HP, as in A1).
Usage (repo root): python3 lab_report/sim_vs_real/2026-12-07_vaf_reachability/compare.py FIT_DIR A1_SIM_DIR
Writes compare.tsv and hist.tsv next to this script.
"""
import bisect
import csv
import glob
import statistics as st
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / '2026-12-07_a1_cn_hp_layer'))
import stats as A1  # noqa: E402


def sim_vaf(pattern):
    out = []
    for p in sorted(glob.glob(pattern)):
        for r in csv.DictReader(open(p), delimiter='\t'):
            a, d = int(r['VAR_COUNT']), int(r['DEPTH'])
            if a >= A1.MIN_ALT:
                out.append(a / d)
    return out


def ks(x, y):
    xs, ys = sorted(x), sorted(y)
    pts = sorted(set(xs) | set(ys))
    return max(abs(bisect.bisect_right(xs, v) / len(xs) - bisect.bisect_right(ys, v) / len(ys)) for v in pts)


def main():
    fit, a1 = sys.argv[1], sys.argv[2]
    cols = ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2')
    real = {'HG008': A1.real_table(A1.HG, cols + ('ref_unphased', 'alt_unphased'))['vaf'],
            'HCC1395': A1.real_table(A1.HCC, cols + ('ref_untagged', 'alt_untagged'))['vaf']}
    shared = sim_vaf(f'{a1}/diplosim/s*/diplosim.tsv')
    rows, hist = [], []
    for name, rv in real.items():
        own = sim_vaf(f'{fit}/{name}/s*/diplosim.tsv')
        for label, sv in (('own', own), ('shared', shared)):
            dm, d = st.median(sv) - st.median(rv), ks(sv, rv)
            rows.append([name, label, len(rv), len(sv), round(st.median(rv), 3), round(st.median(sv), 3),
                         round(dm, 3), round(d, 3), '像' if abs(dm) <= 0.05 and d <= 0.10 else '不像'])
        for label, xs in (('real', rv), ('own', own), ('shared', shared)):
            cnt = [0] * 20
            for x in xs:
                cnt[min(int(x * 20), 19)] += 1
            hist += [[name, label, f'{b / 20:.2f}', f'{c / len(xs):.4f}'] for b, c in enumerate(cnt)]
    with open(HERE / 'compare.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['dataset', 'params', 'n_real', 'n_sim', 'median_real', 'median_sim', 'median_diff', 'ks_d', 'verdict'])
        w.writerows(rows)
    with open(HERE / 'hist.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['dataset', 'source', 'bin_lo', 'fraction'])
        w.writerows(hist)
    print(open(HERE / 'compare.tsv').read())


if __name__ == '__main__':
    main()
