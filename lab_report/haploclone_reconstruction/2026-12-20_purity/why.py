"""Why trees fail at low purity (rule arm). Per tree and purity: right? (truth as score.py); otherwise which true clones share a reconstructed cluster (majority cluster of
each clone's SNVs), with the CCF gap and SNV counts; siblings drawn as a chain: number of 01/10-type reads that separate them. usage: python3 why.py > why.txt"""
import collections, contextlib, io, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; F = [int(x) for x in open(H + '/../2026-12-20_joint_fresh50/seeds.txt').read().split()]
PS = [f'{i / 10:.1f}' for i in range(3, 11)]; nm = lambda x: T.NAME.get(x, x)
for name, S in (('fresh 50', F), ('original 50', T.S)):
    print('=====', name); cat = {p: collections.defaultdict(list) for p in PS}
    for s in S:
        row = []; W0 = f'{X}purity1.0/s{s}'; tt = {r['clone']: (r['parent'], float(r['true_ccf'])) for r in T.tsv(W0 + '/in/truth_tree.tsv')}; det = []
        ccf = {c: v[1] for c, v in tt.items()}; trunk = max(ccf, key=ccf.get)
        for p in PS:
            W = f'{X}purity{p}/s{s}'; tr = [T.truth(W, 5), T.truth(W, 1)]; t = T.tree(W, 'rust_rule'); ok = T.shape(t) in {T.shape(x) for x in tr}; row.append('o' if ok else 'x')
            if ok: continue
            tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}; cl = {r['mutation_id']: r['clone_id'] for r in T.tsv(W + '/tree/rust_rule.tsv')}
            seen = [r['mutation_id'] for r in T.tsv(W + '/work/a1.tsv')]; n = collections.Counter(tc[m] for m in seen); maj = {c: collections.Counter(cl[m] for m in seen if tc[m] == c).most_common(1)[0][0] for c in n}
            if len(t) < len(tr[0]):
                pr = [(a, b) for i, a in enumerate(maj) for b in list(maj)[i + 1:] if maj[a] == maj[b]]
                if not pr: k = 'merge?'; d = '?'
                else:
                    a, b = min(pr, key=lambda q: abs(ccf[q[0]] - ccf[q[1]])); g = abs(ccf[a] - ccf[b]); k = 'merge-trunk' if trunk in (a, b) else 'merge-sub'; d = f'{ccf[a]:.2f}/{ccf[b]:.2f} gap {g:.2f} n {n[a]}/{n[b]}'
            elif len(t) > len(tr[0]): k, d = 'over', f'K {len(t)}'
            else:
                k = f'{nm(T.shape(tr[0]))}->{nm(T.shape(t))}'; sub = [c for c in ccf if c != trunk]; c01 = 0
                for r in T.tsv(W + '/in/pairs.tsv'):
                    a, b = tc.get(r['mutation_i']), tc.get(r['mutation_j'])
                    if a in sub and b in sub and a != b: big = max(a, b, key=ccf.get); c01 += int(r['n01' if a == big else 'n10'])
                d = 'ccf ' + '/'.join(f'{ccf[c]:.2f}' for c in sub) + f' small-only reads {c01}'
            cat[p][k].append(s); det.append(f'{p}:{k} {d}')
        print(s, nm(T.shape({c: v[0] for c, v in tt.items()})), 'ccf', sorted((round(v, 2) for v in ccf.values()), reverse=True), ''.join(row), '|', ' ; '.join(det))
    for p in PS: print('purity', p, {k: (len(v), v) for k, v in cat[p].items()})
