"""Nine trees: read pairs between the two merged clones and reads that tell them apart, per draw, next to the joint model's answer.
Parent->child: telling read = parent SNV without the child SNV (10). Siblings: 10 or 01 (never 11). usage: python3 why.py"""
import csv, collections, sys
sys.path.insert(0, '.')
D = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
P = {24: '53', 28: '51', 4: '53', 42: '51', 10: '51', 39: '51', 25: '52', 34: '51', 60: '15'}
def kj(p):
    k = 1
    for l in open(p):
        f = l.split('\t')
        if float(f[3]) > .01: break
        k = int(f[0]) + 1
    return k
print('tree', 'relation', 'ccf', 'gap', 'SNVs seen (q0)', 'per draw: pairs/telling reads/joint K', sep='\t')
for s, (a, b) in P.items():
    o = []
    for q in range(5):
        W = f'{D}q{q}/s{s}'; T = {r['mutation_id']: r for r in rd(W + '/in/truth.tsv')}; tr = {r['clone']: r for r in rd(W + '/in/truth_tree.tsv')}
        sib = tr[a]['parent'] == tr[b]['parent']; n = t = 0
        for p in rd(W + '/in/pairs.tsv'):
            x, y = T.get(p['mutation_i']), T.get(p['mutation_j'])
            if not x or not y or x['allele'] != y['allele'] or {x['clone'], y['clone']} != {a, b}: continue
            v = [int(p[k]) for k in ('n11', 'n10', 'n01', 'n00')]
            if not sum(v): continue
            if x['clone'] != a: v[1], v[2] = v[2], v[1]
            n += 1; t += v[1] + (v[2] if sib else 0)
        if q == 0: c = collections.Counter(r['clone'] for r in T.values())
        o.append(f"{n}/{t}/{kj(W + '/kpath_joint.tsv')}")
    f = [float(tr[k]['true_ccf']) for k in (a, b)]
    print(s, 'sib' if sib else 'parent-child', f'{f[0]:.2f}/{f[1]:.2f}', f'{abs(f[0]-f[1]):.3f}', f'{c[a]}/{c[b]}', *o, sep='\t')
