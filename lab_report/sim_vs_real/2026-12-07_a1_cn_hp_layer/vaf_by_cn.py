"""A1 (2026-12-07): real cell lines' VAF distribution split by the SNV site's copy-number state.

User 2026-12-07: 先說明 COLO829、HCC1395、HG008 的 VAF 圖比例（插入第九頁後面）.
Same SNV filter as stats.py (>= 3 alt on the SNV's HP, >= 90% of tagged alt there).
  HG008   total VAF; state from NIST CN_HAP1/CN_HAP2 of the site.
  HCC1395 total VAF; state from ASCAT total/minor in per_snv_hp.tsv (sites without ASCAT dropped).
  COLO829 hVAF only (the VCF depth is the SNV's HP contig); grouped by that HP's copy number (INFO/CN).
States: 1+1 | LOH1 (one HP lost, 1 copy left) | LOH2 (one HP lost, >= 2 copies left) | gain (both HPs, total > 2 or 2+1 ...).
Writes vaf_by_cn.tsv: dataset, group, bin_lo, fraction_of_all_SNVs (bars stack to the dataset's histogram).
"""
import csv
import gzip
from collections import Counter
from pathlib import Path

import stats as S

HERE = Path(__file__).resolve().parent


def state(a, b):
    lo, hi = min(a, b), max(a, b)
    if lo == 0 and hi == 0:
        return None
    if lo == 0:
        return 'LOH1' if hi == 1 else 'LOH2'
    if lo == 1 and hi == 1:
        return '1+1'
    return 'gain'


def rows():
    for r in csv.DictReader(open(S.HG), delimiter='\t'):
        v = S.from_counts(*(int(r[c]) for c in ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_unphased', 'alt_unphased')))
        st = state(int(r['cn_hp1']), int(r['cn_hp2']))
        if v and st:
            yield 'HG008', st, v[2]
    for r in csv.DictReader(open(S.HCC), delimiter='\t'):
        if r['call'] != 'assigned' or r['ascat_total'] in ('None', ''):
            continue
        v = S.from_counts(*(int(r[c]) for c in ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_untagged', 'alt_untagged')))
        t, m = int(r['ascat_total']), int(r['ascat_minor'])
        st = state(t - m, m)
        if v and st:
            yield 'HCC1395', st, v[2]
    for l in gzip.open(S.COLO, 'rt'):
        if l[0] == '#':
            continue
        f = l.rstrip('\n').split('\t')
        if f[6] != 'PASS':
            continue
        d = dict(zip(f[8].split(':'), f[9].split(':')))
        ad, dp = [int(x) for x in d['AD'].split(',')], int(d['DP'])
        info = dict(x.split('=', 1) for x in f[7].split(';') if '=' in x)
        cn = info.get('CN', '').lstrip('>')  # '>CN4' = more than 4 copies -> CN4 group
        if len(ad) < 2 or ad[1] < S.MIN_ALT or dp == 0 or not cn.startswith('CN'):
            continue
        k = int(cn[2:].split(',')[0]) if cn[2:].split(',')[0].isdigit() else None
        if k is None or k == 0:
            continue
        yield 'COLO829', f'CN{min(k, 4)}', ad[1] / dp


def main():
    n, cnt = Counter(), Counter()
    for ds, g, x in rows():
        n[ds] += 1
        cnt[(ds, g, min(int(x * 20), 19))] += 1
    with open(HERE / 'vaf_by_cn.tsv', 'w') as fh:
        fh.write('dataset\tgroup\tbin_lo\tfraction\n')
        for (ds, g, b), c in sorted(cnt.items()):
            fh.write(f'{ds}\t{g}\t{b / 20:.2f}\t{c / n[ds]:.4f}\n')
    for ds in n:
        tot = Counter()
        for (d, g, _), c in cnt.items():
            if d == ds:
                tot[g] += c
        print(ds, n[ds], {g: round(c / n[ds], 3) for g, c in sorted(tot.items())})


if __name__ == '__main__':
    main()
