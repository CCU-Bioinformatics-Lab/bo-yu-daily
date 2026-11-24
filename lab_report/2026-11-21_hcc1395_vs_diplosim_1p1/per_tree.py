"""Per-statistic check: is the HCC1395 1+1 value inside the range of 20 simulated trees (min-max) ?
Rule fixed before looking: inside the simulated min-max of 20 trees = "same range"; outside = "differs".
Usage: python3 -I per_tree.py REAL_per_snv_hp.tsv SIM_DIR/in*/data_hp.tsv
"""
import csv, sys, statistics as st

def stats(rows):
    dep = [sum(r.values()) for r in rows]
    vaf = sorted((r['a1'] + r['a2'] + r['au']) / d for r, d in zip(rows, dep) if d > 0)
    q = lambda xs, p: xs[int(p * (len(xs) - 1))]
    one = two = h1 = 0; hpv = []; share = []
    for r in rows:
        ta = r['a1'] + r['a2']
        t1, t2 = r['a1'] + r['r1'], r['a2'] + r['r2']
        if t1 + t2 >= 10: share.append(t1 / (t1 + t2))
        if ta < 3: continue
        side1 = r['a1'] >= r['a2']
        if max(r['a1'], r['a2']) / ta >= 0.9:
            one += 1; h1 += side1
            a, f = (r['a1'], r['r1']) if side1 else (r['a2'], r['r2'])
            hpv.append(a / (a + f))
        else:
            two += 1
    share.sort(); hpv.sort()
    m = st.mean(dep)
    return {
        "depth median": st.median(dep), "depth VMR": st.pvariance(dep) / m,
        "VAF Q1": q(vaf, .25), "VAF median": q(vaf, .5), "VAF Q3": q(vaf, .75),
        "alt on one HP": one / (one + two), "HP1 share of SNVs": h1 / one,
        "HP-VAF >= 0.9": sum(v >= .9 for v in hpv) / len(hpv),
        "HP1 depth share IQR": q(share, .75) - q(share, .25),
    }

def load(f, real):
    out = []
    for r in csv.DictReader(open(f), delimiter='\t'):
        if real:
            if not (r['ascat_total'] == '2' and r['ascat_minor'] == '1'): continue
            k = ('alt_hp1', 'alt_hp2', 'alt_untagged', 'ref_hp1', 'ref_hp2', 'ref_untagged')
        else:
            k = ('alt_hp1', 'alt_hp2', 'alt_unphased', 'ref_hp1', 'ref_hp2', 'ref_unphased')
        out.append(dict(zip(('a1', 'a2', 'au', 'r1', 'r2', 'ru'), (int(r[x]) for x in k))))
    return out

real = stats(load(sys.argv[1], True))
sims = [stats(load(f, False)) for f in sys.argv[2:]]
print(f"statistic\tHCC1395_1+1\tsim_min\tsim_median\tsim_max\tverdict")
for k, v in real.items():
    xs = sorted(s[k] for s in sims)
    verdict = "same range" if xs[0] <= v <= xs[-1] else ("higher" if v > xs[-1] else "lower")
    print(f"{k}\t{v:.3f}\t{xs[0]:.3f}\t{st.median(xs):.3f}\t{xs[-1]:.3f}\t{verdict}")
