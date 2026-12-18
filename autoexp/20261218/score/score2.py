"""usage: python3 score.py <set> <arm> [arm ...]   reads W/k_<arm>.txt, W/ident2.tsv.
strict = K equals K_true (clones with >= 5 SNVs at alt >= 1) or K_any (clones with any SNV); range (user 12-18, option B) = K_sep <= K <= K_any;
sep = strict on the trees where every pair of clones is separable (all of these must be right). 'always3' = trivial control. Paired McNemar vs first arm."""
import sys, glob
from math import comb
D = f'/bip8_disk/boyu114/autoexp_20261218_data/sets/{sys.argv[1]}'; arms = sys.argv[2:]
V = {}
for W in sorted(glob.glob(D + '/s*'), key=lambda w: int(w.split('/s')[-1])):
    try: V[W.split('/s')[-1]] = (open(W + '/ident2.tsv').read().rstrip('\n').split('\t'), {a: 3 if a == 'always3' else int(open(f'{W}/k_{a}.txt').read()) for a in arms})
    except FileNotFoundError as e: print('missing', e.filename)
def ok(v, a):
    kt, ka, ks = map(int, v[0][:3]); k = v[1][a]; return k in (kt, ka), ks <= k <= ka, kt == ks
for a in arms:
    r = {s: ok(v, a) for s, v in V.items()}; sep = [x[0] for x in r.values() if x[2]]
    print(f'{sys.argv[1]:5s} {a:8s} n {len(r)} | strict {sum(x[0] for x in r.values())} | range {sum(x[1] for x in r.values())} | separable trees right {sum(sep)}/{len(sep)} | under {sum(v[1][a] < int(v[0][0]) for v in V.values())} over {sum(v[1][a] > int(v[0][1]) for v in V.values())} | strict by K ' +
          ' '.join(f'{k}:{sum(x[0] for s, x in r.items() if V[s][0][0] == k)}/{sum(V[s][0][0] == k for s in r)}' for k in sorted({v[0][0] for v in V.values()})))
    if a != arms[0]:
        for q, nm in ((0, 'strict'), (1, 'range')):
            b = sum(ok(v, a)[q] > ok(v, arms[0])[q] for v in V.values()); c = sum(ok(v, a)[q] < ok(v, arms[0])[q] for v in V.values()); m = b + c
            print(f'      {nm} vs {arms[0]} {b}:{c} p {min(1, 2 * sum(comb(m, i) for i in range(min(b, c) + 1)) / 2 ** m) if m else 1:.2g}')
    print('      separable but wrong:', [(s, 'K', v[0][0], 'got', v[1][a]) for s, v in V.items() if ok(v, a)[2] and not ok(v, a)[0]])
