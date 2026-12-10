"""HG008 germline het sites from ClairS-TO (tumour ONT) for rho: FILTER == NonSomatic, SNV, DP >= 20,
in 1+1 bins (1 Mb bins whose majority SNV copy number in data_hp.tsv is 1+1). Writes two TSVs (ref, alt):
AF 0.3-0.7 filtered (as in 20261208b attempt 31) and unfiltered. Usage: python3 hg008_het.py OUT_PREFIX"""
import csv, gzip, sys, collections
out = sys.argv[1]
bins = collections.defaultdict(collections.Counter)
for r in csv.DictReader(open('/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv'), delimiter='\t'):
    ch, pos = r['mutation_id'].split(':')[:2]
    bins[ch, int(pos) // 1_000_000][(r['cn_hp1'], r['cn_hp2']) in (('1', '1'),)] += 1
ok = {k for k, c in bins.items() if c[True] > c[False]}
f1, f2 = open(out + '_af.tsv', 'w'), open(out + '_noaf.tsv', 'w')
for f in (f1, f2): f.write('ref\talt\n')
for line in gzip.open('/big8_disk/yungjen114/data/HG008/ONT/ClairS_TO_ss_v0_3_0/snv.vcf.gz', 'rt'):
    if line[0] == '#': continue
    x = line.rstrip('\n').split('\t')
    if x[6] != 'NonSomatic' or len(x[3]) != 1 or len(x[4]) != 1: continue
    if (x[0], int(x[1]) // 1_000_000) not in ok: continue
    fmt = dict(zip(x[8].split(':'), x[9].split(':')))
    if fmt.get('GT') not in ('0/1', '0|1', '1|0'): continue
    ad = fmt['AD'].split(','); r_, a_ = int(ad[0]), int(ad[1])
    if r_ + a_ < 20: continue
    f2.write(f'{r_}\t{a_}\n')
    if 0.3 <= a_ / (r_ + a_) <= 0.7: f1.write(f'{r_}\t{a_}\n')
