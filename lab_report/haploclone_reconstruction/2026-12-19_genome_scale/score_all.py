"""All 50 trees, quick arm (last week's HP clustering + read-pair ordering), new SNV positions in every draw: 200 Mb vs 1 Gb. usage: python3 score_all.py"""
import sys, os, io, contextlib
from math import comb
from multiprocessing import Pool
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
LEFT = [1, 20, 29, 10, 24, 28, 5, 9, 22, 36, 77]; CL = {'close': (10, 24, 28), 'trunk': (1, 20, 29), 'siblings': (5, 9, 22, 36, 77)}
def f(x):
    F, a, q, s = x; W = f'{T.D}g{F}/q{q}/s{s}'
    if not os.path.exists(f'{W}/tree/{a}.nwk'): return x, None
    return x, T.shape(T.tree(W, a)) in {T.shape(T.truth(W, 5)), T.shape(T.truth(W, 1))}
if __name__ == '__main__':
    R = dict(Pool(30).map(f, [(F, a, q, s) for F in (1, 5) for a in ('lastweek_vaf100', 'lastweek_hp1') for q in range(5) for s in T.S]))
    print('missing', sum(v is None for v in R.values()))
    for a in ('lastweek_vaf100', 'lastweek_hp1'):
        for F in (1, 5):
            print(a, f'x{F}', 'right per draw of 50', [sum(bool(R[F, a, q, s]) for s in T.S) for q in range(5)], {k: f"{sum(bool(R[F, a, q, s]) for q in range(5) for s in v)}/{5 * len(v)}" for k, v in CL.items()})
        d = [sum(bool(R[5, a, q, s]) - bool(R[1, a, q, s]) for q in range(5)) for s in T.S]; u, v = sum(x > 0 for x in d), sum(x < 0 for x in d); m = u + v
        print('   x5 vs x1 trees better', u, 'worse', v, 'p', f'{min(1, 2 * sum(comb(m, i) for i in range(min(u, v) + 1)) / 2 ** m):.2g}')
