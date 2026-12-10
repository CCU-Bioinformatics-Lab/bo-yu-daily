"""Exploration (autoexp 20261210b): ref share on the carrying HP at trunk-like balanced SNVs (hVAF > 0.8, carrying depth
>= 20), split by the longest homopolymer touching the site (reference, +-10 bp) and by mutation class (C>T at dipyrimidine,
other C>T, other). Pooled ref share = sum(ref) / sum(depth) on the carrying HP; site share with ref >= 1.
usage: context.py  (all 7 lines)"""
import sys, gzip, csv, collections
import pysam
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval')
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'; Q = '/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/'
G = '/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta'
G8 = '/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta'
T = {'HG008': (Q + 'HG008.snv.tsv.gz', G8), 'COLO829': (Q + 'COLO829.snv.tsv.gz', G)}
T.update({l: (P + l + '.snv.tsv.gz', G) for l in ['HCC1395', 'H2009', 'HCC1937', 'H1437', 'HCC1954']})
COMP = str.maketrans('ACGT', 'TGCA')
def hp_len(seq, i):
    best = 1
    for j in (i - 1, i + 1):  # homopolymer adjacent to the site (the alt base may extend it)
        if 0 <= j < len(seq):
            b = seq[j]; k = j; n = 0
            step = -1 if j < i else 1
            while 0 <= k < len(seq) and seq[k] == b: n += 1; k += step
            best = max(best, n)
    return best
def cls(ref, alt, seq, i):
    r, a, l, rr = ref, alt, seq[i - 1], seq[i + 1]
    if r in 'GA': r, a, l, rr = r.translate(COMP), a.translate(COMP), seq[i + 1].translate(COMP), seq[i - 1].translate(COMP)
    if r == 'C' and a == 'T': return 'C>T_dipyr' if (l in 'CT' or rr in 'CT') else 'C>T_other'
    return 'other'
print('line\tgroup\tn_sites\tpooled_ref_share\tsites_ref_ge1')
for line, (path, ref) in T.items():
    fa = pysam.FastaFile(ref); acc = collections.defaultdict(lambda: [0, 0, 0, 0])
    with gzip.open(path, 'rt') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            g = lambda k: int(r[k])
            ltd, lnd = float(r['loc_tumor_depth'] or 0), float(r['loc_normal_depth'] or 0)
            h1, h2 = float(r['loc_hp1'] or 0), float(r['loc_hp2'] or 0)
            if not (h1 + h2 >= 50 and 0.4 <= h1 / (h1 + h2) <= 0.6): continue
            a1, a2 = g('hp1_alt'), g('hp2_alt')
            c = '1' if a1 >= a2 else '2'
            alt, ref_c = g('hp' + c + '_alt'), g('hp' + c + '_ref'); d = alt + ref_c
            if d < 20 or alt / d <= 0.8: continue
            p = int(r['pos']); seq = fa.fetch(r['chrom'], p - 11, p + 10).upper()
            if len(seq) != 21: continue
            h = hp_len(seq, 10); hk = 'hp1' if h == 1 else ('hp2-3' if h <= 3 else 'hp4+')
            for k in ('all', hk, cls(r['ref'], r['alt'], seq, 10)):
                a = acc[k]; a[0] += 1; a[1] += ref_c; a[2] += d; a[3] += ref_c > 0
    for k in ('all', 'hp1', 'hp2-3', 'hp4+', 'C>T_dipyr', 'C>T_other', 'other'):
        a = acc[k]
        if a[0]: print(f'{line}\t{k}\t{a[0]}\t{a[1] / a[2]:.4f}\t{a[3] / a[0]:.3f}')
