"""N1 scoring: SC4 vs baseline (base_h1/h4/h5, majority >= 2 of 3) with score_noise.score (artefact-majority clone = extra clone;
o2o/exact on true SNVs). Same for clean tune2 (no artefacts) for comparison. Also artefact placement.
usage: python3 score_n1.py [noisy_dir] [clean_dir]"""
import sys, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213'); sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score_noise import score
from score import p2
D = '/bip8_disk/boyu114/autoexp_20261213b_data'
N = sys.argv[1] if len(sys.argv) > 1 else f'{D}/n1/L36n'; C = sys.argv[2] if len(sys.argv) > 2 else f'{D}/tune2/L36'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def place(W, arm):  # artefacts in true-majority clones / in artefact-majority clones / outlier
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    ic = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/{arm}_map.tsv') if int(r['clone_id']) >= 0}
    b = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): b[c][tc[m]] += 1
    maj = {c: x.most_common(1)[0][0] for c, x in b.items()}
    a = [m for m, t in tc.items() if t == '0']
    return (sum(1 for m in a if m in ic and maj[ic[m]] != '0'), sum(1 for m in a if m in ic and maj[ic[m]] == '0'), sum(1 for m in a if m not in ic), len(a))
def one(W):
    bs = [score(f'{W}/in', f'{W}/base_h{h}_map.tsv', f'{W}/base_h{h}_map.nwk') for h in (1, 4, 5)]
    x = score(f'{W}/in', f'{W}/sc4_map.tsv', f'{W}/sc4_map.nwk')
    return bs, x
res = {}
for s in range(3001, 3121):
    k = 3 + (s - 3001) // 40
    try: res[s] = (k, one(f'{N}/s{s}'), one(f'{C}/s{s}'))
    except FileNotFoundError: print('missing', s)
def maj(bs, m): return int(sum(q[m] for q in bs) >= 2)
print('per K: metric  noisy: base / sc4 (sc4 win:loss vs base, p) || clean: base / sc4 (win:loss) || sc4 noisy vs clean (lose:gain), base noisy vs clean')
for g in (3, 4, 5, 'all'):
    S = [s for s in res if g == 'all' or res[s][0] == g]; out = [f'K={g} n={len(S)}']
    for m in ('k', 'o2o', 'exact'):
        nb = [maj(res[s][1][0], m) for s in S]; ns = [res[s][1][1][m] for s in S]
        cb = [maj(res[s][2][0], m) for s in S]; cs = [res[s][2][1][m] for s in S]
        w = sum(a > b for a, b in zip(ns, nb)); l = sum(a < b for a, b in zip(ns, nb))
        cw = sum(a > b for a, b in zip(cs, cb)); cl = sum(a < b for a, b in zip(cs, cb))
        out.append(f'{m}: noisy {sum(nb)}/{sum(ns)} ({w}:{l} p {p2(w, l):.2g}) clean {sum(cb)}/{sum(cs)} ({cw}:{cl} p {p2(cw, cl):.2g})'
                   f' sc4 n-vs-c -{sum(a < b for a, b in zip(ns, cs))}+{sum(a > b for a, b in zip(ns, cs))} base -{sum(a < b for a, b in zip(nb, cb))}+{sum(a > b for a, b in zip(nb, cb))}')
    print(' | '.join(out))
for g in (3, 4, 5, 'all'):
    S = [s for s in res if g == 'all' or res[s][0] == g]
    ks = collections.Counter(res[s][1][1]['ki'] - res[s][0] for s in S); kb = collections.Counter(res[s][1][0][0]['ki'] - res[s][0] for s in S)
    sp_s = sum(res[s][1][1]['spur'] for s in S); sp_b = sum(q['spur'] for s in S for q in res[s][1][0]) / 3
    print(f'K={g}: inferred-true K  sc4 {dict(sorted(ks.items()))}  base_h1 {dict(sorted(kb.items()))} | spurious clones total sc4 {sp_s} base(mean of 3) {sp_b:.1f}')
P = {'sc4': [0, 0, 0, 0], 'base(mean3)': [0, 0, 0, 0]}
for s in res:
    W = f'{N}/s{s}'
    for i, v in enumerate(place(W, 'sc4')): P['sc4'][i] += v
    for h in (1, 4, 5):
        for i, v in enumerate(place(W, f'base_h{h}')): P['base(mean3)'][i] += v / 3
for k, v in P.items(): print(f'artefacts {k}: in true clones {v[0]:.0f}, own (artefact-majority) clusters {v[1]:.0f}, outlier {v[2]:.0f}, total {v[3]:.0f}')
