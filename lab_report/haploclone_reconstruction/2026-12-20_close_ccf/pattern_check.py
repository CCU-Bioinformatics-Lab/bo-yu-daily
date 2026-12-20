"""User's rule (no noise): parent-child on one HP = {00,10,11} or {00,01,11}; 10 and 01 together is illegal. Re-check on raw pair tables, no truth orientation.
1) every same-HP SNV pair of all 100 trees x 5 runs, class by TRUE relation x observed pattern. 2) close parent-child trees below the trunk: patterns of the cross pairs per run.
3) proof without truth that two non-trunk clones exist: a pair with a 10 or 01 read whose two SNVs both show a ref read on their own HP. usage: python3 pattern_check.py > pattern_check.txt"""
import collections, contextlib, io, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; F = [int(x) for x in open(H + '/../2026-12-20_joint_fresh50/seeds.txt').read().split()]
CL = [('q', s) for s in (4, 39, 10, 24, 28)] + [('fresh', s) for s in (31022, 31033, 31034)]
def pat(r):
    x, y, z = (int(r[k]) > 0 for k in ('n11', 'n10', 'n01'))
    if y and z: return '10+01' + ('+11' if x else '')
    return ('11+' if x else 'no11,') + 'one-sided' if y or z else ('11 only' if x else '00 only')
tab = collections.defaultdict(collections.Counter); P = collections.Counter(); det = {}
for d, S in (('q', T.S), ('fresh', F)):
    for s in S:
        for q in range(5):
            W = f'{X}{d}{q}/s{s}'; tr = T.tsv(W + '/in/truth_tree.tsv'); par = {r['clone']: r['parent'] for r in tr}; ccf = {r['clone']: float(r['true_ccf']) for r in tr}
            tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}; ref = {r['mutation_id']: int(r['ref_hp1' if r['snv_hp'] == 'HP1' else 'ref_hp2']) for r in T.tsv(W + '/work/a1.tsv')}
            up = lambda c: {c} | (up(par[c]) if c in par and par[c] in par else set())
            c = sorted(ccf, key=lambda x: -ccf[x]); cross = collections.Counter(); proof = 0; ones = 0
            for r in T.tsv(W + '/in/pairs.tsv'):
                i, j = r['mutation_i'], r['mutation_j']
                if i not in ref or j not in ref: continue
                a, b = tc[i], tc[j]; rel = 'same clone' if a == b else 'parent-child' if a in up(b) or b in up(a) else 'siblings'; p = pat(r); tab[rel][p] += 1
                dis = int(r['n10']) + int(r['n01'])
                if {a, b} == {c[1], c[2]}: cross[p] += 1; ones += dis
                if dis and ref[i] and ref[j]: proof += 1
            K = 1
            for l in open(W + '/kpath_joint.tsv'):
                f = l.split('\t')
                if float(f[3]) > .01: break
                K = int(f[0]) + 1
            P[proof > 0, K >= 3] += 1
            if (d, s) in CL: det[d, s, q] = (dict(cross), ones, proof, K)
print('1) pairs by true relation'); [print(' ', k, dict(v)) for k, v in tab.items()]
print('2,3) close parent-child, per run: cross-pair patterns | 10/01 reads | proof pairs | K found')
Z = collections.Counter()
for d, s in CL:
    for q in range(5):
        x = det[d, s, q]; print(' ', d, s, 'run', q, *x, sep=' | '); Z[x[2] > 0, x[3] >= 3] += 1
print('close 8x5 (proof, K>=3):', dict(Z)); print('all 500 runs (proof, K>=3):', dict(P))
