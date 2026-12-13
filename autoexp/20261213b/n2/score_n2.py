"""N2 scoring (n1/score_n1.py logic via score_noise.score; in/truth.tsv already holds only retained SNVs).
Per version: base (majority of h1/h4/h5) / sc4 for k, o2o, exact, per K, paired sc4 vs base; plus noisy N1 and clean tune2 rows.
usage: python3 score_n2.py"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213'); sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score_noise import score
from score import p2
D = '/bip8_disk/boyu114/autoexp_20261213b_data'
SETS = [('clean tune2', f'{D}/tune2/L36'), ('noisy N1', f'{D}/n1/L36n'), ('oracle', f'{D}/n2/oracle'), ('t78', f'{D}/n2/t78'), ('t60', f'{D}/n2/t60')]
def one(W):
    return [score(f'{W}/in', f'{W}/base_h{h}_map.tsv', f'{W}/base_h{h}_map.nwk') for h in (1, 4, 5)], score(f'{W}/in', f'{W}/sc4_map.tsv', f'{W}/sc4_map.nwk')
maj = lambda bs, m: int(sum(q[m] for q in bs) >= 2)
for name, N in SETS:
    res = {}
    for s in range(3001, 3121):
        try: res[s] = (3 + (s - 3001) // 40, one(f'{N}/s{s}'))
        except FileNotFoundError: pass
    print(f'== {name} (n={len(res)})')
    for g in (3, 4, 5, 'all'):
        S = [s for s in res if g == 'all' or res[s][0] == g]; out = [f'K={g}']
        for m in ('k', 'o2o', 'exact'):
            b = [maj(res[s][1][0], m) for s in S]; x = [res[s][1][1][m] for s in S]
            w = sum(p > q for p, q in zip(x, b)); l = sum(p < q for p, q in zip(x, b))
            out.append(f'{m} base/sc4 {sum(b)}/{sum(x)} ({w}:{l} p {p2(w, l):.2g})')
        sp_s = sum(res[s][1][1]['spur'] for s in S); sp_b = sum(q['spur'] for s in S for q in res[s][1][0]) / 3
        out.append(f'spur sc4 {sp_s} base {sp_b:.1f}')
        print(' | '.join(out))
