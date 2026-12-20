"""Close pairs on one lineage, both below the trunk: per run, 10 reads (older mutation only) and whether the two clones were separated. usage: python3 per_run.py > per_run.txt"""
import contextlib, io, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; tot = {}
for d, s in (('q', 4), ('q', 39), ('q', 10), ('q', 24), ('q', 28), ('fresh', 31022), ('fresh', 31033), ('fresh', 31034)):
    o = []
    for q in range(5):
        W = f'{X}{d}{q}/s{s}'; ccf = {r['clone']: float(r['true_ccf']) for r in T.tsv(W + '/in/truth_tree.tsv')}; c = sorted(ccf, key=lambda x: -ccf[x]); a, b = c[1], c[2]
        tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}; seen = {r['mutation_id'] for r in T.tsv(W + '/work/a1.tsv')}; x = both = 0
        for r in T.tsv(W + '/in/pairs.tsv'):
            i, j = r['mutation_i'], r['mutation_j']
            if not {i, j} <= seen or {tc[i], tc[j]} != {a, b}: continue
            x += int(r['n10'] if tc[i] == a else r['n01']); both += int(r['n11'])
        K = 1
        for l in open(W + '/kpath_joint.tsv'):
            f = l.split('\t')
            if float(f[3]) > .01: break
            K = int(f[0]) + 1
        o.append((x, both, K >= 3)); k = min(x, 2); tot.setdefault(k, [0, 0]); tot[k][0] += K >= 3; tot[k][1] += 1
    print(s, 'CCF', ccf[a], ccf[b], '(10 reads, 11 reads, separated):', o)
for k in sorted(tot): print('10 reads', k if k < 2 else '>=2', 'separated', tot[k][0], '/', tot[k][1])
