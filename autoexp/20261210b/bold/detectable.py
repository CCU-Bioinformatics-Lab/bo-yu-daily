"""Outer loop 2, candidate 3 (surprise 7): is X1 under-splitting from haploclone, or from undetectable true clones?
detectable clone = true subclone with CCF >= c and >= m SNVs (trunk always counts). Compare to observed n_obs.
usage: detectable.py <obs_dir>"""
import csv, sys, collections, glob, os
o = sys.argv[1]; nobs = {}
for r in csv.DictReader(open(o + '/obs_clones.tsv'), delimiter='\t'): nobs[r['tumor_id']] = int(r['n_obs'])
T = []
for w in sorted(glob.glob(o + '/work/t*')):
    tt = w + '/in/truth_tree.tsv'
    if not os.path.exists(tt): continue
    ccf = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(tt), delimiter='\t')}
    nsnv = collections.Counter(r['clone'] for r in csv.DictReader(open(w + '/in/truth.tsv'), delimiter='\t'))
    T.append((w, ccf, nsnv))
sub = [c for _, ccf, _ in T for k, c in ccf.items() if c < 0.999]
q = lambda x: [round(sorted(x)[int(f * (len(x) - 1))], 2) for f in (0.1, 0.5, 0.9)]
print(f'tumours {len(T)}; true subclone CCF q10/50/90 {q(sub)} (n={len(sub)}); true N dist', collections.Counter(len(c) for _, c, _ in T))
print('obs N dist', collections.Counter(nobs.values()))
for c in (0.1, 0.2, 0.3):
    for m in (20, 50):
        det = [sum(1 for k, v in ccf.items() if v >= 0.999 or (v >= c and ns[k] >= m)) for _, ccf, ns in T]
        print(f'c>={c} m>={m}: detectable N dist {dict(sorted(collections.Counter(det).items()))}; frac N<=2 {sum(d<=2 for d in det)/len(det):.2f}')
