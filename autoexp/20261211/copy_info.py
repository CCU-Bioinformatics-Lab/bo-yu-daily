"""Upper-bound probe (direction card 2, A): in copy-labelled WGD sims, do same-read pair patterns of SUBCLONAL SNV pairs
separate the true relation (same clone / ancestor-descendant / different lineages)? usage: copy_info.py <sim dir glob>"""
import csv, glob, sys, collections
def cls(n11, n10, n01):
    a, b, c = n11 >= 2, n10 >= 2, n01 >= 2
    return 'cis' if a and not b and not c else 'nested' if a and (b != c) else 'split' if (not a) and b and c else 'fourg' if a and b and c else 'other'
T = collections.defaultdict(collections.Counter)
for d in sorted(glob.glob(sys.argv[1])):
    R = {r['VAR_POS']: r for r in csv.DictReader(open(f'{d}/diplosim.tsv'), delimiter='\t')}
    par = {r['Child']: r['Parent'] for r in csv.DictReader(open(f'{d}/diplosim_treeedges.tsv'), delimiter='\t')}
    def anc(c):
        out = set()
        while c in par: c = par[c]; out.add(c)
        return out
    for q in csv.DictReader(open(f'{d}/diplosim_pairs.tsv'), delimiter='\t'):
        n = [int(q[k]) for k in ('N11', 'N10', 'N01', 'N00')]
        if sum(n) < 8: continue
        a, b = R[q['VAR_POS_I']], R[q['VAR_POS_J']]
        if not (0 < float(a['TRUE_CCF']) < 0.99 and 0 < float(b['TRUE_CCF']) < 0.99): continue
        ca, cb = a['CLUSTER'], b['CLUSTER']
        rel = 'same' if ca == cb else 'anc-desc' if (ca in anc(cb) or cb in anc(ca)) else 'other-lineage'
        T[rel][cls(*n[:3])] += 1
for rel, c in T.items():
    n = sum(c.values()); print(rel, n, {k: round(v / n, 2) for k, v in sorted(c.items())})
