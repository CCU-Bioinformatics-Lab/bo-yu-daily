"""Calibration: HG008 ONT p23 per-HP read counts at the PASS SNVs of any VCF, NIST CNV 1+1 segments only (same read rule as
lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_counts_allcn.py). Also writes the VCF's AF.
usage (repo root): python3 -I autoexp/20261213/calib/hg008_counts_vcf.py VCF OUT.tsv [--jobs 24]"""
import argparse, csv, gzip, importlib.util, sys
from multiprocessing import Pool
from pathlib import Path
ROOT = Path('/bip8_disk/boyu114/main_work')
spec = importlib.util.spec_from_file_location('build_input', ROOT / 'lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/build_input.py')
bi = importlib.util.module_from_spec(spec); sys.modules['build_input'] = bi; spec.loader.exec_module(bi)
spec2 = importlib.util.spec_from_file_location('allcn', ROOT / 'lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_counts_allcn.py')
ac = importlib.util.module_from_spec(spec2); sys.modules['allcn'] = ac; spec2.loader.exec_module(ac)
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('vcf'); ap.add_argument('out', type=Path); ap.add_argument('--jobs', type=int, default=24)
    a = ap.parse_args(); seg = ac.segments(); sites, af = [], {}
    for l in gzip.open(a.vcf, 'rt'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        if f[6] != 'PASS' or len(f[3]) != 1 or len(f[4]) != 1: continue
        if ac.find(seg, f[0], int(f[1])) != (1, 1): continue
        key = (f[0], int(f[1]), f[3], f[4]); fmt = dict(zip(f[8].split(':'), f[9].split(':')))
        af[key] = fmt.get('AF', 'NA'); sites.append((*key, bi.BAM))
    print(f'PASS SNVs in 1+1 segments: {len(sites)}', flush=True)
    with Pool(a.jobs) as pool: res = pool.map(bi.count, sites, chunksize=20)
    cols = ['chrom', 'pos', 'af', 'ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_unphased', 'alt_unphased']
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t'); w.writerow(cols)
        for (c, pos, r, al, _), n in res: w.writerow([c, pos, af[(c, pos, r, al)]] + [n[k] for k in cols[3:]])
    print('written', a.out)
if __name__ == '__main__': main()
