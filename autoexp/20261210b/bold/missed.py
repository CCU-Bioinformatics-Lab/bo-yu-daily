"""Which true subclones does haploclone miss in X1? A true clone is 'found' if >=50% of its SNVs sit in one inferred
cluster that holds no majority of any other true clone (i.e., it is not merged). Report found rate by SNV count & CCF bins.
usage: missed.py <obs_dir>"""
import csv, sys, glob, os, collections
F = collections.Counter(); N = collections.Counter()
for w in sorted(glob.glob(sys.argv[1] + '/work/t*')):
    if not os.path.exists(w + '/map.tsv') or int(w.rsplit('/t', 1)[1]) < int(os.environ.get('TMIN', '0')): continue
    ccf = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(w + '/in/truth_tree.tsv'), delimiter='\t')}
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(w + '/in/truth.tsv'), delimiter='\t')}
    ic = {r['mutation_id']: r['clone_id'] for r in csv.DictReader(open(w + '/map.tsv'), delimiter='\t')}
    by = collections.defaultdict(collections.Counter)
    for m, c in tc.items():
        if m in ic: by[c][ic[m]] += 1
    maj = {c: v.most_common(1)[0][0] for c, v in by.items() if v}
    owners = collections.Counter(maj.values())
    for c, v in by.items():
        n = sum(v.values()); k = maj[c]
        found = v[k] / n >= 0.5 and owners[k] == 1
        if ccf[c] >= 0.999: continue
        sb = '<50' if n < 50 else ('50-150' if n < 150 else '>=150')
        cb = '<0.2' if ccf[c] < 0.2 else ('0.2-0.5' if ccf[c] < 0.5 else ('0.5-0.8' if ccf[c] < 0.8 else '>=0.8'))
        for key in (('snv', sb), ('ccf', cb)): N[key] += 1; F[key] += found
for k in sorted(N): print(k, f'found {F[k]}/{N[k]}')
