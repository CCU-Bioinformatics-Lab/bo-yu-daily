"""Stricter 'found' for probe 6/7: as missed.py, plus the inferred cluster must be >= 70% made of that true clone's SNVs
(guards against a trunk-split cluster that happens to swallow a subclone). usage: missed_pure.py <obs_dir>"""
import csv, sys, glob, os, collections
F = collections.Counter(); N = collections.Counter(); P = collections.Counter()
for w in sorted(glob.glob(sys.argv[1] + '/work/t*')):
    if not os.path.exists(w + '/map.tsv') or int(w.rsplit('/t', 1)[1]) < int(os.environ.get('TMIN', '0')): continue
    ccf = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(w + '/in/truth_tree.tsv'), delimiter='\t')}
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(w + '/in/truth.tsv'), delimiter='\t')}
    ic = {r['mutation_id']: r['clone_id'] for r in csv.DictReader(open(w + '/map.tsv'), delimiter='\t')}
    by = collections.defaultdict(collections.Counter); size = collections.Counter(ic.values())
    for m, c in tc.items():
        if m in ic: by[c][ic[m]] += 1
    maj = {c: v.most_common(1)[0][0] for c, v in by.items()}; owners = collections.Counter(maj.values())
    for c, v in by.items():
        if ccf[c] >= 0.999: continue
        n = sum(v.values()); k = maj[c]; found = v[k] / n >= 0.5 and owners[k] == 1
        pure = found and v[k] / size[k] >= 0.7
        cb = '<0.2' if ccf[c] < 0.2 else ('0.2-0.5' if ccf[c] < 0.5 else ('0.5-0.8' if ccf[c] < 0.8 else '>=0.8'))
        N[cb] += 1; F[cb] += found; P[cb] += pure
for k in sorted(N): print(k, f'found {F[k]}/{N[k]}  pure {P[k]}/{N[k]}')
