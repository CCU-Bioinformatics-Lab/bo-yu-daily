"""A1 (2026-12-07): HG008 ONT p23 per-HP read counts for ClairS PASS SNVs in ALL NIST CNV segments.

Same read haplotag rule as ../../hg008_tree/2026-11-13_hg008_bulk_rebuild/build_input.py (count()),
but without the 1+1 filter; each SNV gets CN_HAP1 / CN_HAP2 of its NIST CNV v0.6 PASS segment.
SNVs outside any PASS segment are dropped.
Usage (repo root): python3 -I lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_counts_allcn.py OUT.tsv [--jobs 24]
"""
import argparse
import bisect
import collections as co
import csv
import gzip
import importlib.util
import sys
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location(
    'build_input', ROOT / 'lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/build_input.py')
bi = importlib.util.module_from_spec(spec)
sys.modules['build_input'] = bi  # so worker processes can pickle bi.count
spec.loader.exec_module(bi)


def segments():
    """chrom -> sorted [(start0, end0, cn_hp1, cn_hp2)] from the NIST CNV PASS bed (cols 4, 5 = CN_HAP1, CN_HAP2)."""
    seg = co.defaultdict(list)
    for l in open(bi.CNV):
        f = l.rstrip('\n').split('\t')
        if f[0].startswith('#'):
            continue
        seg[f[0]].append((int(f[1]), int(f[2]), int(f[4]), int(f[5])))
    for k in seg:
        seg[k].sort()
    return seg


def find(seg, c, p):
    iv = seg.get(c, [])
    i = bisect.bisect_right([s for s, *_ in iv], p - 1) - 1
    if i >= 0 and iv[i][0] <= p - 1 < iv[i][1]:
        return iv[i][2], iv[i][3]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out', type=Path)
    ap.add_argument('--jobs', type=int, default=24)
    a = ap.parse_args()
    seg = segments()
    sites, cn = [], {}
    for l in gzip.open(bi.CL, 'rt'):
        if l[0] == '#':
            continue
        f = l.split('\t')
        if f[6] != 'PASS' or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        hit = find(seg, f[0], int(f[1]))
        if hit is None:
            continue
        key = (f[0], int(f[1]), f[3], f[4])
        cn[key] = hit
        sites.append((*key, bi.BAM))
    print(f'ClairS PASS SNVs in NIST CNV PASS segments: {len(sites)}', flush=True)
    with Pool(a.jobs) as pool:
        res = pool.map(bi.count, sites, chunksize=20)
    cols = ['chrom', 'pos', 'cn_hp1', 'cn_hp2', 'ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_unphased', 'alt_unphased']
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(cols)
        for (c, pos, r, al, _), n in res:
            h1, h2 = cn[(c, pos, r, al)]
            w.writerow([c, pos, h1, h2] + [n[k] for k in cols[4:]])
    print('written', a.out)


if __name__ == '__main__':
    main()
