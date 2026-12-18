"""usage: python3 score.py <file>: strict (K == K_true or K_any) for hpr1 and bulk+sc, per set; truly wrong list for set fix"""
import sys, collections
from math import comb
R = collections.defaultdict(list)
for l in open(sys.argv[1]): x = l.split(); R[x[0]].append((x[1], *map(int, x[2:7])))
for s, v in sorted(R.items()):
    ok = lambda r, j: r[j] in (r[1], r[2]); b = sum(ok(r, 5) > ok(r, 4) for r in v); c = sum(ok(r, 5) < ok(r, 4) for r in v)
    print(f'{s:5s} n {len(v)} strict bulk {sum(ok(r,4) for r in v)} -> +sc {sum(ok(r,5) for r in v)} ({b}:{c}) | +sc under {sum(r[5]<r[1] for r in v)} over {sum(r[5]>r[2] for r in v)} | wrong:', [(r[0], r[1], r[5]) for r in v if not ok(r, 5)][:14])
