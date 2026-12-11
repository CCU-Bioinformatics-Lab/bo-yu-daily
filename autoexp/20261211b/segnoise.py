"""T13: perturb segment fraction seg_phi like an imperfect CN caller: per distinct (a, b, phi) segment state, phi' = clip(phi +
N(0, sd), 0, 1) with one draw per state (seeded by the input path), and with prob q the second state is missed (phi' = 0).
usage: segnoise.py IN OUT sd q"""
import csv, sys, zlib
import numpy as np
src, out, sd, q = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
rng = np.random.default_rng(zlib.crc32(src.encode()))
R = list(csv.DictReader(open(src), delimiter='\t')); new = {}
for r in R:
    k = (r['seg_a1'], r['seg_a2'], r['seg_b1'], r['seg_b2'], r['seg_phi'])
    if k not in new:
        ph = float(r['seg_phi'])
        new[k] = 0.0 if ph > 0 and rng.random() < q else min(1.0, max(0.0, ph + rng.normal(0, sd))) if ph > 0 else 0.0
    r['seg_phi'] = round(new[k], 4)
w = csv.DictWriter(open(out, 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
