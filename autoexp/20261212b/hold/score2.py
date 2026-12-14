"""Holdout scoring: arms hpp vs pa (or given), majority over haploclone seeds 1-3, linear/branch split, paired McNemar.
usage: python3 hold/score.py [cfg=c100d25] [armA=pa] [armB=hpp]"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
R = '/bip8_disk/boyu114/main_work/autoexp/20261212b/hold'; N = '/bip8_disk/boyu114/autoexp_20261212b_data/' + os.environ.get('HOLD', 'hold')
cfg, A, Bm = (sys.argv[1:] + ['c100d25', 'pa', 'hpp'][len(sys.argv) - 1:])[:3]
SFX = os.environ.get('SFX', ''); L = open(f'{R}/lin{SFX}.txt').read().split(); B = open(f'{R}/br{SFX}.txt').read().split()
def sc(s, arm, h):
    W = f'{N}/{cfg}/s{s}'; O = f'{W}/{arm}/h{h}'; d = f'{W}/sc_{arm}_h{h}'; os.makedirs(d, exist_ok=True)
    for a, b in (('in', f'{W}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
        if not os.path.lexists(f'{d}/{a}'): os.symlink(b, f'{d}/{a}')
    return S.score(d, 'x')
def maj(arm): return {s: {m: int(sum(sc(s, arm, h)[m] for h in (1, 2, 3)) >= 2) for m in ('k', 'o2o', 'exact')} for s in L + B}
a, b = maj(A), maj(Bm)
for name, r in ((A, a), (Bm, b)):
    print(name, ' | '.join(f"{m} lin {sum(r[s][m] for s in L)} br {sum(r[s][m] for s in B)} all {sum(r[s][m] for s in L+B)}" for m in ('k', 'o2o', 'exact')))
for m in ('o2o', 'exact'):
    up = [s for s in L+B if a[s][m] > b[s][m]]; dn = [s for s in L+B if a[s][m] < b[s][m]]
    print(f'{m} {A} vs {Bm}: {len(up)}:{len(dn)} p {S.p2(len(up), len(dn)):.2g} up {up} down {dn}')
