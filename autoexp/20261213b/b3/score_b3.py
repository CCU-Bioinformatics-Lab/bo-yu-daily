"""B3 scoring with bin/score.py (K right, one-to-one, exact; paired exact McNemar). Baseline = majority of haploclone h1/h4/h5.
Rows (b3/<set>_g = SC7g, run_g.sh): clean tune2 (no errors; SC7 = SC4 there), n2/oracle (HP mis-tag 0.002 only), b3/pb, b3/ont. usage: python3 score_b3.py"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
D = '/bip8_disk/boyu114/autoexp_20261213b_data'
SETS = [('clean', f'{D}/tune2/L36', ('sc4',)), ('mistag', f'{D}/n2/oracle', ('sc4', 'sc7')),
        ('pb', f'{D}/b3/pb', ('sc4', 'sc7')), ('ont', f'{D}/b3/ont', ('sc4', 'sc7')),
        ('pb_g (SC7g: E 0.006)', f'{D}/b3/pb_g', ('sc7',)), ('ont_g (SC7g: E 0.028)', f'{D}/b3/ont_g', ('sc7',))]
M = ('k', 'o2o', 'exact')
def one(W, arms):
    b = [score(W, f'base_h{h}') for h in (1, 4, 5)]
    out = {m: int(sum(x[m] for x in b) >= 2) for m in M}
    res = {'base': out}
    for a in arms: res[a] = score(W, a)
    return res
def cmp(R, S, a, c, m):
    w = sum(R[s][a][m] > R[s][c][m] for s in S); l = sum(R[s][a][m] < R[s][c][m] for s in S)
    return f'{w}:{l} p {p2(w, l):.2g}'
allr = {}
for name, N, arms in SETS:
    R = {}
    for s in range(3001, 3121):
        W = f'{N}/s{s}'
        if all(os.path.exists(f'{W}/{a}_map.nwk') for a in ('base_h1', 'base_h4', 'base_h5') + arms): R[s] = one(W, arms)
    allr[name] = R
    print(f'== {name} (n={len(R)})')
    for m in M:
        line = f'  {m:5} ' + ' '.join(f'{a} {sum(R[s][a][m] for s in R)}' for a in ('base',) + arms)
        line += ''.join(f' | {a} vs base {cmp(R, R, a, "base", m)}' for a in arms)
        if 'sc7' in arms and 'sc4' in arms: line += f' | sc7 vs sc4 {cmp(R, R, "sc7", "sc4", m)}'
        print(line)
    for g in (3, 4, 5):
        S = [s for s in R if 3 + (s - 3001) // 40 == g]
        print(f'  K={g} exact ' + ' '.join(f'{a} {sum(R[s][a]["exact"] for s in S)}/{len(S)}' for a in ('base',) + arms)
              + ' | k ' + ' '.join(f'{a} {sum(R[s][a]["k"] for s in S)}' for a in ('base',) + arms))
    if 'sc7' in arms or 'sc4' in arms:
        over = {a: sum(R[s][a]['ki'] > R[s][a]['kt'] for s in R) for a in arms}
        under = {a: sum(R[s][a]['ki'] < R[s][a]['kt'] for s in R) for a in arms}
        print('  over-split ' + ' '.join(f'{a} {over[a]}' for a in arms) + ' | under-split ' + ' '.join(f'{a} {under[a]}' for a in arms))
# error cost per arm: same seeds, clean vs ont / pb
for a in ('base', 'sc4'):
    for n in ('pb', 'ont'):
        S = [s for s in allr[n] if s in allr['clean']]
        w = sum(allr[n][s][a]['exact'] > allr['clean'][s][a]['exact'] for s in S); l = sum(allr[n][s][a]['exact'] < allr['clean'][s][a]['exact'] for s in S)
        print(f'{a} exact clean -> {n}: {sum(allr["clean"][s][a]["exact"] for s in S)} -> {sum(allr[n][s][a]["exact"] for s in S)} (n={len(S)}, gain:loss {w}:{l} p {p2(w, l):.2g})')
# SC7g (E = alt->ref + mis-tag) vs SC7 (E = alt->ref) on the same trees
for n, g in (('pb', 'pb_g (SC7g: E 0.006)'), ('ont', 'ont_g (SC7g: E 0.028)')):
    A, G = allr[n], allr[g]; S = [s for s in A if s in G]
    for m in M:
        w = sum(G[s]['sc7'][m] > A[s]['sc7'][m] for s in S); l = sum(G[s]['sc7'][m] < A[s]['sc7'][m] for s in S)
        print(f'{n} {m}: sc7 {sum(A[s]["sc7"][m] for s in S)} -> sc7g {sum(G[s]["sc7"][m] for s in S)} ({w}:{l} p {p2(w, l):.2g})')
