"""Score ablations a-d vs frozen scratch and baseline majority (base_h1/h4/h5). run from /bip8_disk/boyu114/main_work."""
import sys
sys.path.insert(0, 'autoexp/20261213b/bin')
from score import score
from math import comb
S = "1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77".split()
D = '/bip8_disk/boyu114/autoexp_20261213b_data/r1/L36'
GAIN = ['9', '30', '32', '18', '36', '63']
p2 = lambda b, c: 1.0 if b + c == 0 else min(1.0, 2 * sum(comb(b + c, i) for i in range(min(b, c) + 1)) / 2 ** (b + c))
R = {}
for s in S:
    W = f'{D}/s{s}'; r = {x: score(W, x) for x in ['scratch'] + [f'abl_{y}' for y in 'abcd']}
    bs = [score(W, f'base_h{h}') for h in (1, 4, 5)]
    r['base'] = {m: int(sum(x[m] for x in bs) >= 2) for m in ('k', 'o2o', 'exact')}; R[s] = r
for x in ['scratch', 'base'] + [f'abl_{y}' for y in 'abcd']:
    e = lambda s, m='exact': R[s][x][m]
    line = f"{x:8} exact {sum(e(s) for s in S)}/50 k {sum(e(s,'k') for s in S)} o2o {sum(e(s,'o2o') for s in S)}"
    for ref in ('scratch', 'base'):
        if ref == x: continue
        b = sum(R[s][x]['exact'] > R[s][ref]['exact'] for s in S); c = sum(R[s][x]['exact'] < R[s][ref]['exact'] for s in S)
        line += f" | vs {ref} +{b}/-{c} p{p2(b, c):.2g}"
    lost = [f"s{s}" for s in S if R[s]['scratch']['exact'] > R[s][x]['exact']]; won = [f"s{s}" for s in S if R[s]['scratch']['exact'] < R[s][x]['exact']]
    print(line, '| lost vs scratch', lost, 'won', won)
print('gained trees (scratch 1, base 0): exact per ablation a b c d, ki')
for s in GAIN: print(f"s{s}", [R[s][f'abl_{y}']['exact'] for y in 'abcd'], [R[s][f'abl_{y}'].get('ki') for y in 'abcd'], 'kt', R[s]['scratch']['kt'])
