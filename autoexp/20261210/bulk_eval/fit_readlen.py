#!/usr/bin/env python3
"""Fit gamma read-length (shape a, mean L, intercept c) to real co-occurrence decay (attempt B5).
f(d) = c * E[(R - d)+] / L with R ~ Gamma(a, L/a); E[(R-d)+] from sorted unit draws with prefix sums."""
import random, math, bisect
real = {'H2009': [0.94,0.88,0.84,0.79,0.75,0.70,0.66,0.62,0.58,0.54], 'H1437': [0.94,0.90,0.86,0.83,0.79,0.76,0.73,0.70,0.67,0.64],
        'HCC1395': [0.89,0.78,0.66,0.56,0.46,0.36,0.28,0.22,0.16,0.12], 'HCC1954': [0.94,0.89,0.84,0.80,0.76,0.72,0.68,0.65,0.60,0.57]}
rng = random.Random(1); n = 20000
tab = {}
for a in [0.5, 1, 1.5, 2, 3, 5, 10, 100]:
    z = sorted(rng.gammavariate(a, 1 / a) for _ in range(n))  # mean 1
    suf = [0.0] * (n + 1)
    for i in range(n - 1, -1, -1): suf[i] = suf[i + 1] + z[i]
    tab[a] = (z, suf)
def frac(a, t):  # E[(Z - t)+] for unit-mean Z
    z, suf = tab[a]; i = bisect.bisect_right(z, t)
    return (suf[i] - t * (n - i)) / n
for l, y in real.items():
    best = None; fixed = None
    for a in tab:
        for L in range(6000, 60001, 500):
            base = [frac(a, (d + 0.5) * 1000 / L) for d in range(10)]
            for c in [0.92, 0.94, 0.96, 0.98, 1.0]:
                e = sum((c * b - q) ** 2 for b, q in zip(base, y))
                if best is None or e < best[0]: best = (e, a, L, c)
                if a == 100 and (fixed is None or e < fixed[0]): fixed = (e, a, L, c)
    print(f'{l}: best shape {best[1]} mean L {best[2]} c {best[3]} rmse {math.sqrt(best[0]/10):.4f} | fixed-like (shape 100) L {fixed[2]} rmse {math.sqrt(fixed[0]/10):.4f}')
