"""verify_3 strict criterion: one-to-one recovery = every cluster's majority clone is distinct, every true clone's majority
cluster is distinct, and #clusters == #true clones (clones with >=1 SNV in input). Paired McNemar between two features.
usage: strict.py '<cfg glob>' A B"""
import csv, glob, sys, collections
from math import comb
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def one2one(I, f):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
    bc = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in cl.items():
        if m in tc: bc[c][tc[m]] += 1; bt[tc[m]][c] += 1
    cm = [x.most_common(1)[0][0] for x in bc.values()]; tm = [x.most_common(1)[0][0] for x in bt.values()]
    return len(bc) == len(bt) and len(set(cm)) == len(cm) and len(set(tm)) == len(tm)
def p2(b, c):
    n = b + c; k = min(b, c)
    return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
A, B = sys.argv[2], sys.argv[3]; a_only = b_only = na = nb = n = 0
for W in sorted(glob.glob(sys.argv[1])):
    for f in glob.glob(f'{W}/{A}/clusters/clusters_s*.tsv'):
        s = f.split('_s')[-1][:-4]; g = f'{W}/{B}/clusters/clusters_s{s}.tsv'
        try: x = one2one(f'{W}/in/in{s}', f); y = one2one(f'{W}/in/in{s}', g)
        except FileNotFoundError: continue
        n += 1; na += x; nb += y; a_only += x and not y; b_only += y and not x
print(f'{sys.argv[1].split("/")[-1]} trees {n}: one-to-one {A} {na} {B} {nb}  ({B}-only {b_only} vs {A}-only {a_only}, p {p2(a_only, b_only):.2g})')
