"""Aggregate an arm over a set: majority over haploclone seeds (>= 2 of 3) of k / o2o / exact; per K and purity cell; per-seed totals.
usage: python3 agg.py SETDIR ARM [ARM2]   (SETDIR = .../tune/<noise>; seeds 1-60 -> K 3/4/5; purity dirs p1.0 p0.7)
With ARM2: paired McNemar ARM2 vs ARM on exact."""
import sys, os, glob
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_noise import score
def p2(b, c):
    n = b + c; k = min(b, c); return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
def arm_res(S, arm, seeds=(1, 4, 5), K=None):
    out = {}
    for P in ('p1.0', 'p0.7'):
        for W in glob.glob(f'{S}/{P}/s*'):
            s = int(W.rsplit('/s', 1)[1]); ms = [f'{W}/{arm}/h{h}' for h in seeds]
            if not all(os.path.exists(f'{m}/map.nwk') for m in ms): continue
            r = [score(f'{W}/in', f'{m}/map.tsv', f'{m}/map.nwk') for m in ms]
            k = r[0]['kt']
            out[(P, s)] = dict(K=k, per=r, **{m: int(sum(x[m] for x in r) * 2 > len(r)) for m in ('k', 'o2o', 'exact')},
                               spur=sum(x['spur'] for x in r) / len(r), art_in=sum(x['n_art_in'] for x in r) / len(r),
                               art=r[0]['n_art'], tout=sum(x['n_true_out'] for x in r) / len(r))
    return out
def report(S, arm):
    R = arm_res(S, arm); n = len(R)
    print(f'== {S} {arm}: {n} units')
    for m in ('k', 'o2o', 'exact'):
        cells = ' '.join(f'{P}/K{k} {sum(v[m] for (p, s), v in R.items() if p == P and v["K"] == k)}' for P in ('p1.0', 'p0.7') for k in (3, 4, 5))
        print(f'  {m:5} {sum(v[m] for v in R.values())}/{n}   {cells}')
    for i in range(3):
        print(f'  seed#{i} exact {sum(v["per"][i]["exact"] for v in R.values())} k {sum(v["per"][i]["k"] for v in R.values())}')
    print(f'  mean spurious clones {sum(v["spur"] for v in R.values())/n:.2f}  artefacts in clones {sum(v["art_in"] for v in R.values())/n:.1f}/{sum(v["art"] for v in R.values())/n:.1f}  true->outlier {sum(v["tout"] for v in R.values())/n:.1f}')
    return R
if __name__ == '__main__':
    S = sys.argv[1]; A = report(S, sys.argv[2])
    if len(sys.argv) > 3:
        B = report(S, sys.argv[3]); ks = A.keys() & B.keys()
        b = sum(B[x]['exact'] > A[x]['exact'] for x in ks); c = sum(B[x]['exact'] < A[x]['exact'] for x in ks)
        print(f'  {sys.argv[3]} vs {sys.argv[2]} exact {b}:{c} p {p2(b, c):.3g}')
