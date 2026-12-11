"""Probe A (direction card 2): pattern mix of same-HP SNV pairs in 2+2 (both SNVs) with and without --pair-copy-reads,
and share of subclonal SNVs with >= 1 pair having >= 8 spanning reads. usage: copy_probe.py <sim dir glob>"""
import csv, glob, sys, collections
def cls(n11, n10, n01):
    a, b, c = n11 >= 2, n10 >= 2, n01 >= 2
    return 'cis' if a and not b and not c else 'nested' if a and (b != c) else 'split' if (not a) and b and c else 'fourg' if a and b and c else 'other'
tot = collections.Counter(); sub = cov = 0
for d in sorted(glob.glob(sys.argv[1])):
    R = {r['VAR_POS']: r for r in csv.DictReader(open(f'{d}/diplosim.tsv'), delimiter='\t')}
    st = lambda r: (round(float(r['CN_A'])), round(float(r['CN_B'])))
    seen = set()
    for q in csv.DictReader(open(f'{d}/diplosim_pairs.tsv'), delimiter='\t'):
        n = [int(q[k]) for k in ('N11', 'N10', 'N01', 'N00')]
        if sum(n) < 8: continue
        a, b = R[q['VAR_POS_I']], R[q['VAR_POS_J']]
        seen.update([q['VAR_POS_I'], q['VAR_POS_J']])
        if st(a) == st(b) == (2, 2): tot[cls(*n[:3])] += 1
    s = [k for k, r in R.items() if 0 < float(r['TRUE_CCF']) < 0.99]
    sub += len(s); cov += sum(k in seen for k in s)
n = sum(tot.values())
print('2+2 pairs', n, {k: round(v / n, 3) for k, v in sorted(tot.items())}, '| subclonal SNVs with an 8-read pair', f'{cov}/{sub} = {cov / max(sub, 1):.2f}')
