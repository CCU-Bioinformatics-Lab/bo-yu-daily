"""EDA: bulk VAF of real HG008 subclonal SNVs (from read scan states) vs diplosim subclonal VAF.
usage: python3 sub_vaf.py <snv_table> <reads_dir> <platform> <sim_dir>..."""
import sys, collections
tab, rd, plat, sims = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
cls = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] != 'chrom': cls[(f[0], f[1])] = (f[9], f[8])
alt = collections.Counter(); dep = collections.Counter()
for l in open(f'{rd}/{plat}.reads.tsv'):
    f = l.rstrip('\n').split('\t')
    for x in f[9].split(','):
        p, s = x.split(':')
        if s in 'AR': dep[(f[1], p)] += 1; alt[(f[1], p)] += s == 'A'
def hist(v):
    bins = [0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 1.01]; h = collections.Counter()
    for x in v:
        for a, b in zip(bins, bins[1:]):
            if a <= x < b: h[f'{a}-{b}'] += 1
    n = len(v); return ' '.join(f'{k}:{h[k]/n:.2f}' for k in [f'{a}-{b}' for a, b in zip(bins, bins[1:])]) + f'  (n={n})'
for c in ('truncal', 'private', 'shared_clean', 'shared_lost', 'shared_absent_in_loh'):
    v = [alt[k] / dep[k] for k, (cc, _) in cls.items() if cc == c and dep[k] >= 10]
    print(f'real {plat} {c:22s}', hist(v))
v = []
for d in sims:
    for l in open(f'{d}/diplosim.tsv'):
        f = l.split('\t')
        if f[0] != 'VAR_POS' and float(f[10]) < 0.999: v.append(float(f[8]))
print('diplosim subclonal TRUE_VAF  ', hist(v))
# private SNVs: by number of clones labelled
nl = collections.defaultdict(list)
for k, (cc, lab) in cls.items():
    if cc == 'private' and dep[k] >= 10: nl[lab].append(alt[k] / dep[k])
print('private by clone (median VAF, n):', {k: (round(sorted(x)[len(x)//2], 3), len(x)) for k, x in sorted(nl.items())})
