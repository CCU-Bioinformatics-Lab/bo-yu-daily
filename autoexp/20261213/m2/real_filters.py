"""M2 step 1: frozen per-site filters on real HG008 calls (explore/work/site_features_nb.tsv: all 658 FPs, TP subsample by VAF
stratum), rules fixed before any tree result:
  hp    minor-HP alt significant under mistag: P(Bin(alt_phased, 0.002) >= minor) < 0.001   (long read: HP)
  end   mean relative position of alt along its reads < 0.2                               (read level)
  div   alt reads' divergence minus ref reads' > 0.02                                       (read level)
  dens  >= 2 other PASS calls within 10 kb                                                   (position)
  norm  >= 2 alt reads in the matched normal                                                (needs normal)
  unph  (added 14:50, frozen before tree results) >= 2 alt reads and >= half of them unphased (long read: phasing); hpu = hp OR unph
  lr    hp OR end OR div (long-read read-level combination); all = any of the five
TP removal is weighted to the full TP VAF strata (1+1 in-bed TP: VAF<0.2 10, 0.2-0.4 / >=0.4 from calib/hg008_tn counts).
Writes per filter the rate table of the FPs that survive (same rule as calib/fp_table.py) to OUTDIR/fp_rates_<f>.tsv and prints
FP kept share, TP removed share."""
import csv, sys
from scipy.stats import binom
OUT = sys.argv[1]
rows = list(csv.DictReader(open('/bip8_disk/boyu114/autoexp_20261213_data/explore/work/site_features_nb.tsv'), delimiter='\t'))
f = lambda r, k: float(r[k]) if r[k] not in ('', 'nan', 'NA', 'None') else float('nan')
def flags(r):
    a1, a2 = int(r['alt_hp1']), int(r['alt_hp2']); ta = a1 + a2; mn = min(a1, a2)
    hp = ta > 0 and binom.sf(mn - 1, ta, 0.002) < 0.001
    end = f(r, 'alt_relpos') < 0.2; div = f(r, 'd_div') > 0.02; dens = f(r, 'nb10k') >= 2; norm = f(r, 'n_norm_alt') >= 2
    au = int(r['alt_unph']); unph = (au + ta) >= 2 and au / (au + ta) >= 0.5
    d = dict(hp=hp, end=end, div=div, dens=dens, norm=norm, unph=unph, hpu=hp or unph); d['lr'] = hp or end or div; d['all'] = any(d[k] for k in ('hp', 'end', 'div', 'dens', 'norm'))
    return d
# full 1+1 in-bed TP VAF strata (same selection as calib/hg008_tn.py)
import gzip, bisect, collections
N = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_'
iv = {}
for l in open(N + 'all.bed'):
    x = l.split('\t'); iv.setdefault(x[0], []).append((int(x[1]), int(x[2])))
for c in iv: iv[c].sort()
sv = {c: [a for a, _ in v] for c, v in iv.items()}
def inb(c, p):
    if c not in iv: return False
    i = bisect.bisect_right(sv[c], p - 1) - 1
    return i >= 0 and p - 1 < iv[c][i][1]
truth = set()
for l in gzip.open(N + 'somatic_tumornormal.vcf.gz', 'rt'):
    if l[0] == '#': continue
    x = l.split('\t', 3); truth.add((x[0], int(x[1])))
full = collections.Counter()
for r in csv.DictReader(open('/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'), delimiter='\t'):
    if r['cn_hp1'] != '1' or r['cn_hp2'] != '1' or not inb(r['chrom'], int(r['pos'])) or (r['chrom'], int(r['pos'])) not in truth: continue
    a = sum(int(r[k]) for k in ('alt_hp1', 'alt_hp2', 'alt_unphased')); d = a + sum(int(r[k]) for k in ('ref_hp1', 'ref_hp2', 'ref_unphased'))
    v = a / d if d else 0; full['lt0.2' if v < 0.2 else '0.2-0.4' if v < 0.4 else 'ge0.4'] += 1
nT = sum(full.values()); print('full TP strata', dict(full))
FL = ['hp', 'end', 'div', 'dens', 'norm', 'lr', 'all', 'unph', 'hpu']
fp = [r for r in rows if r['label'] == 'FP']; tp = [r for r in rows if r['label'] == 'TP']
F = {id(r): flags(r) for r in rows}
print(f"{'filter':6} {'FP removed':>11} {'FP<0.2 removed':>15} {'TP removed (weighted)':>22}")
for k in FL:
    fr = sum(F[id(r)][k] for r in fp) / len(fp)
    lo = [r for r in fp if r['stratum'] == 'lt0.2']; frl = sum(F[id(r)][k] for r in lo) / len(lo)
    tr = sum(full[s] / nT * (sum(F[id(r)][k] for r in tp if r['stratum'] == s) / max(1, sum(r['stratum'] == s for r in tp))) for s in full)
    kept = [r for r in fp if not F[id(r)][k]]
    rates = []
    for r in kept:
        a1, a2, r1, r2 = int(r['alt_hp1']), int(r['alt_hp2']), int(r['ref_hp1']), int(r['ref_hp2'])
        d1, d2 = a1 + r1, a2 + r2
        if d1 < 10 or d2 < 10: continue
        (am, dm), (an, dn) = ((a1, d1), (a2, d2)) if a1 >= a2 else ((a2, d2), (a1, d1))
        rates.append((am / dm, an / dn))
    with open(f'{OUT}/fp_rates_{k}.tsv', 'w') as fh:
        fh.write('rate_major\trate_minor\n'); [fh.write(f'{a:.5f}\t{b:.5f}\n') for a, b in rates]
    print(f'{k:6} {fr:11.3f} {frl:15.3f} {tr:22.3f}   kept FP {len(kept)} (table rows {len(rates)})  artifact_frac {0.153 * len(kept) / len(fp):.4f}')
