"""A1 (2026-12-07): per-SNV HP-layer and total-VAF statistics, real cell lines vs diplosim vs CONIPHER.

Statistics (same definition for every source; X = the HP that carries the SNV, O = the other HP):
  hvaf      alt on X / reads on X (tagged reads only)
  share_x   reads on X / reads on X and O (tagged reads only)
  vaf       all alt / all reads (tagged + untagged)
Kept SNVs: >= 3 alt reads on X, and >= 90% of tagged alt reads on X (real data).
Sources:
  COLO829 T2T (Sohn 2026) VCF: DP and AD are reads on the SNV's HP contig -> hvaf only.
  HCC1395 ONT: ../../2026-10-25_hcc1395_hp_split/tables/per_snv_hp.tsv (call == assigned) -> all three.
  HG008 ONT p23: hg008_ont_hp_counts_allcn.tsv (this folder) -> all three.
  diplosim: SIM_DIR/diplosim/s*/diplosim.tsv; X = ALLELE -> all three.
  CONIPHER tx_simulation: SIM_DIR/conipher/s*/s*.tsv -> vaf only (no HP output).
Usage (repo root): python3 lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/stats.py SIM_DIR
Writes stats_summary.tsv and hist.tsv (0.05-wide bins, fraction of SNVs) next to this script.
"""
import csv
import glob
import gzip
import statistics as st
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
COLO = '/big8_disk/boyu114/benchmark_data/colo829_t2t_sohn2026/somatic_snvs.vcf.gz'
HCC = ROOT / 'lab_report/hp_snv_ratio/2026-10-25_hcc1395_hp_split/tables/per_snv_hp.tsv'
HG = HERE / 'hg008_ont_hp_counts_allcn.tsv'
MIN_ALT, AGREE = 3, 0.9


def from_counts(ref1, alt1, ref2, alt2, refu, altu):
    """Real data: pick X by tagged alt; return (hvaf, share_x, vaf) or None."""
    ta = alt1 + alt2
    if ta < MIN_ALT:
        return None
    if alt1 >= alt2:
        ax, rx, ao, ro = alt1, ref1, alt2, ref2
    else:
        ax, rx, ao, ro = alt2, ref2, alt1, ref1
    if ax < MIN_ALT or ax / ta < AGREE:
        return None
    dx, do = ax + rx, ao + ro
    tot = dx + do + refu + altu
    return ax / dx, dx / (dx + do), (ta + altu) / tot


def colo829():
    out = {'hvaf': []}
    for l in gzip.open(COLO, 'rt'):
        if l[0] == '#':
            continue
        f = l.rstrip('\n').split('\t')
        if f[6] != 'PASS':
            continue
        keys, vals = f[8].split(':'), f[9].split(':')
        d = dict(zip(keys, vals))
        ad = [int(x) for x in d['AD'].split(',')]
        dp = int(d['DP'])
        if len(ad) > 1 and ad[1] >= MIN_ALT and dp > 0:
            out['hvaf'].append(ad[1] / dp)
    return out


def real_table(path, cols):
    out = {'hvaf': [], 'share_x': [], 'vaf': []}
    for r in csv.DictReader(open(path), delimiter='\t'):
        if 'call' in r and r['call'] != 'assigned':
            continue
        v = from_counts(*(int(r[c]) for c in cols))
        if v:
            for k, x in zip(('hvaf', 'share_x', 'vaf'), v):
                out[k].append(x)
    return out


def diplosim(sim):
    out = {'hvaf': [], 'share_x': [], 'vaf': []}
    for p in sorted(glob.glob(f'{sim}/diplosim/s*/diplosim.tsv')):
        for r in csv.DictReader(open(p), delimiter='\t'):
            x, o = ('HP1', 'HP2') if r['ALLELE'] == 'A' else ('HP2', 'HP1')
            ax, rx = int(r[f'{x}_ALT']), int(r[f'{x}_REF'])
            do = int(r[f'{o}_ALT']) + int(r[f'{o}_REF'])
            if ax < MIN_ALT:
                continue
            dx = ax + rx
            out['hvaf'].append(ax / dx)
            out['share_x'].append(dx / (dx + do))
            out['vaf'].append(int(r['VAR_COUNT']) / int(r['DEPTH']))
    return out


def conipher(sim):
    out = {'vaf': []}
    for p in sorted(glob.glob(f'{sim}/conipher/s*/s*.tsv')):
        if p.endswith(('_TX.tsv', '_info.tsv', '_events.tsv', '_cloneprops.tsv', '_treeedges.tsv')):
            continue
        for r in csv.DictReader(open(p), delimiter='\t'):
            a, d = int(float(r['VAR_COUNT'])), int(float(r['DEPTH']))
            if a >= MIN_ALT and d > 0:
                out['vaf'].append(a / d)
    return out


def main():
    sim = sys.argv[1]
    cols = ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2')
    src = {
        'HG008': real_table(HG, cols + ('ref_unphased', 'alt_unphased')),
        'HCC1395': real_table(HCC, cols + ('ref_untagged', 'alt_untagged')),
        'COLO829': colo829(),
        'diplosim': diplosim(sim),
        'CONIPHER': conipher(sim),
    }
    bins = [i / 20 for i in range(21)]
    with open(HERE / 'stats_summary.tsv', 'w') as fs, open(HERE / 'hist.tsv', 'w') as fh:
        fs.write('source\tstat\tn\tq10\tq25\tmedian\tq75\tq90\n')
        fh.write('source\tstat\tbin_lo\tfraction\n')
        for name, d in src.items():
            for stat, xs in d.items():
                if not xs:
                    continue
                q = st.quantiles(xs, n=20)
                fs.write(f'{name}\t{stat}\t{len(xs)}\t{q[1]:.3f}\t{q[4]:.3f}\t{st.median(xs):.3f}\t{q[14]:.3f}\t{q[17]:.3f}\n')
                cnt = [0] * 20
                for x in xs:
                    cnt[min(int(x * 20), 19)] += 1
                for lo, c in zip(bins, cnt):
                    fh.write(f'{name}\t{stat}\t{lo:.2f}\t{c / len(xs):.4f}\n')
    print(open(HERE / 'stats_summary.tsv').read())


if __name__ == '__main__':
    main()
