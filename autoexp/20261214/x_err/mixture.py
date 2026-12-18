"""x_err: two-class read summary for a simulator (good vs low-quality reads), same rules as analyze.py main set.
Usage: python3 mixture.py OUT.reads.tsv.gz  -> TSV: class, reads share, site-obs, ALT->REF, REF->ALT
Classes by arithmetic mean BQ of the read: <10, 10-20, 20-25, >=25."""
import gzip, sys
import numpy as np
cls = [(0, 10), (10, 20), (20, 25), (25, 99)]
acc = {c: [0, 0, 0, 0, 0] for c in cls}  # reads, altN, altE, refN, refE
tot = 0
with gzip.open(sys.argv[1], 'rt') as f:
    next(f)
    for l in f:
        x = l.rstrip('\n').split('\t')
        if int(x[6]) < 20:
            continue
        code = np.array(x[13].split(','), int); ah = np.array(x[15].split(','), int); nd = np.array(x[16].split(','), int)
        ok = (nd > 10) & ((code == 1) | (code == 2))
        c_, a_ = code[ok], ah[ok]
        n1, n2 = (c_ == 1).sum(), (c_ == 2).sum(); t = n1 + n2
        if t < 4 or max(n1, n2) / t < 0.7:
            continue
        hp = 1 if n1 > n2 else 2
        e = c_ != hp; alt = a_ == hp
        mb = float(x[7]); tot += 1
        for c in cls:
            if c[0] <= mb < c[1]:
                a = acc[c]; a[0] += 1; a[1] += alt.sum(); a[2] += (e & alt).sum(); a[3] += (~alt).sum(); a[4] += (e & ~alt).sum()
print('meanBQ\tread_share\treads\tALT->REF\tREF->ALT\tsite_obs')
for c, a in acc.items():
    print(f'{c[0]}-{c[1]}\t{a[0]/tot:.4f}\t{a[0]}\t{a[2]/max(1,a[1]):.4f}\t{a[4]/max(1,a[3]):.4f}\t{a[1]+a[3]}')
