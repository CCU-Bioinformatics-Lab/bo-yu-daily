"""Merge per-chrom worker outputs into final gzipped tables + summary.tsv.

Usage (repo root): python3 autoexp/20261210/bulk/merge.py LINE [LINE ...]
"""
import gzip
import statistics as st
import sys
from pathlib import Path

OUT = Path('/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk')
WORK = OUT / 'work'
CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX']
HDR = {
    'snv': 'chrom pos ref alt depth ref_count alt_count hp1_ref hp1_alt hp2_ref hp2_alt unphased_ref unphased_alt '
           'ps n_otherps normal_depth normal_ref normal_alt loc_n_het loc_tumor_depth loc_normal_depth '
           'loc_n_het_ps loc_hp1 loc_hp2',
    'germ': 'chrom pos ref alt hp1_base ps tumor_depth tumor_ref tumor_alt normal_depth normal_ref normal_alt',
    'pairs': 'chrom pos1 pos2 n_both n_alt_alt n_alt_ref n_ref_alt',
}
NAME = {'snv': 'snv', 'germ': 'germline_normal', 'pairs': 'pairs'}


def merge(line):
    for k in HDR:
        with gzip.open(OUT / f'{line}.{NAME[k]}.tsv.gz', 'wt') as o:
            o.write(HDR[k].replace(' ', '\t') + '\n')
            for c in CHROMS:
                o.write(open(WORK / line / f'{c}.{k}.tsv').read())


def summary(line):
    rows = [l.rstrip('\n').split('\t') for l in gzip.open(OUT / f'{line}.snv.tsv.gz', 'rt')][1:]
    I = {h: i for i, h in enumerate(HDR['snv'].split())}
    g = lambda r, h: int(r[I[h]])
    n = len(rows)
    dep = [g(r, 'depth') for r in rows]
    ndep = [g(r, 'normal_depth') for r in rows]
    alt = sum(g(r, 'alt_count') for r in rows)
    ph_alt = sum(g(r, 'hp1_alt') + g(r, 'hp2_alt') for r in rows)
    ph_reads = sum(g(r, k) for r in rows for k in ('hp1_ref', 'hp1_alt', 'hp2_ref', 'hp2_alt'))
    tot_reads = sum(g(r, 'ref_count') + g(r, 'alt_count') for r in rows)
    vaf = [g(r, 'alt_count') / (g(r, 'ref_count') + g(r, 'alt_count')) for r in rows
           if g(r, 'ref_count') + g(r, 'alt_count') > 0]
    # hVAF: alt / depth on the HP that carries most alt reads (SNVs with >= 3 phased alt reads)
    hv, pure = [], []
    for r in rows:
        a1, a2 = g(r, 'hp1_alt'), g(r, 'hp2_alt')
        if a1 + a2 < 3:
            continue
        h = 'hp1' if a1 >= a2 else 'hp2'
        d = g(r, h + '_ref') + g(r, h + '_alt')
        hv.append(g(r, h + '_alt') / d)
        pure.append(max(a1, a2) / (a1 + a2))
    snv_ps = sum(r[I['ps']] != '.' for r in rows)
    g_rows = [l.rstrip('\n').split('\t') for l in gzip.open(OUT / f'{line}.germline_normal.tsv.gz', 'rt')][1:]
    g_n = [int(r[9]) for r in g_rows]
    g_vaf = [int(r[11]) / (int(r[10]) + int(r[11])) for r in g_rows if int(r[10]) + int(r[11]) >= 10]
    npairs = sum(1 for _ in gzip.open(OUT / f'{line}.pairs.tsv.gz', 'rt')) - 1
    return dict(line=line, n_snv=n, frac_snv_with_ps=round(snv_ps / n, 4),
                frac_reads_phased=round(ph_reads / max(tot_reads, 1), 4),
                frac_alt_reads_phased=round(ph_alt / max(alt, 1), 4),
                median_depth_tumor=st.median(dep), median_depth_normal=st.median(ndep),
                mean_vaf=round(st.mean(vaf), 4), median_vaf=round(st.median(vaf), 4),
                n_snv_hvaf=len(hv), mean_hvaf=round(st.mean(hv), 4), median_hvaf=round(st.median(hv), 4),
                mean_alt_hp_purity=round(st.mean(pure), 4),
                frac_alt_hp_purity_ge90=round(sum(p >= 0.9 for p in pure) / len(pure), 4),
                n_snv_normal_alt_ge2=sum(g(r, 'normal_alt') >= 2 for r in rows),
                germ_n=len(g_rows), germ_median_normal_depth=st.median(g_n),
                germ_mean_normal_vaf=round(st.mean(g_vaf), 4), n_pairs_10kb=npairs)


def main():
    lines = sys.argv[1:]
    out = []
    for l in lines:
        merge(l)
        out.append(summary(l))
    sp = OUT / 'summary.tsv'
    old = {}
    if sp.exists():
        ls = open(sp).read().splitlines()
        for l in ls[1:]:
            old[l.split('\t')[0]] = l
    for d in out:
        old[d['line']] = '\t'.join(map(str, d.values()))
    with open(sp, 'w') as o:
        o.write('\t'.join(out[0].keys()) + '\n')
        for k in sorted(old):
            o.write(old[k] + '\n')
    for d in out:
        print(d)


if __name__ == '__main__':
    main()
