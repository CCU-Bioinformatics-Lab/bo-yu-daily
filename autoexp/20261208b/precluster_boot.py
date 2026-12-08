"""HP pre-clustering with K chosen by a parametric-bootstrap likelihood-ratio test (autoexp 20261208b).
Forward: K = 1, 2, ...; add a cluster while 2*(ll_{K+1} - ll_K) exceeds the (1 - alpha) quantile of the
same statistic on B datasets simulated from the fitted K model (same depths, zero-truncated binomial).
Fitting = hp_precluster.em (numpy) from quantile + seeded random starts.
Usage: python3 precluster_boot.py data_hp.tsv out_clusters.tsv [--B 40] [--alpha 0.05] [--restarts 3]"""
import argparse, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '20261208'))
import hp_precluster as h

def fit(data, k, rng, restarts):
    vafs = sorted(a / d for _, _, a, d in data)
    uniq = sorted(set(round(v, 3) for v in vafs))
    starts = [[vafs[int((i + .5) * len(vafs) / k)] for i in range(k)], [uniq[int((i + .5) * len(uniq) / k)] for i in range(k)]]
    starts += [sorted(rng.uniform(0.01, 1.0, k)) for _ in range(restarts)]
    return max((h.em(data, k, seed_rates=list(s)) for s in starts), key=lambda x: x[0])

def simulate(rates, w, depths, rng):
    out = []
    comp = rng.choice(len(rates), size=len(depths), p=np.array(w) / sum(w))
    for c, d in zip(comp, depths):
        p = min(max(rates[c], 1e-6), 1 - 1e-6)
        a = 0
        while a == 0:  # zero-truncated
            a = rng.binomial(int(d), p)
        out.append(('m', 's', a, d))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('data_hp'); ap.add_argument('out')
    ap.add_argument('--B', type=int, default=40); ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--restarts', type=int, default=3); ap.add_argument('--kmax', type=int, default=8)
    a = ap.parse_args()
    rng = np.random.default_rng(0)
    h.TRUNC = True
    alldata = h.load(a.data_hp)
    data = [x for x in alldata if x[2] > 0]
    depths = [x[3] for x in data]
    k = 1
    cur = fit(data, 1, rng, a.restarts)
    log = []
    while k < a.kmax:
        nxt = fit(data, k + 1, rng, a.restarts)
        T = 2 * (nxt[0] - cur[0])
        null = []
        for _ in range(a.B):
            sim = simulate(cur[1], cur[2], depths, rng)
            null.append(2 * (fit(sim, k + 1, rng, a.restarts)[0] - fit(sim, k, rng, a.restarts)[0]))
        p = (1 + sum(x >= T for x in null)) / (a.B + 1)
        log.append(f'K{k}->{k + 1} T={T:.1f} q95={np.quantile(null, 0.95):.1f} p={p:.3f}')
        if p >= a.alpha:
            break
        k, cur = k + 1, nxt
    ll, rates, w, _ = cur
    h.TRUNC = False
    lab = [max(range(k), key=lambda j: math.log(w[j] + 1e-300) + h.lbin(x[2], x[3], rates[j])) for x in alldata]
    used = sorted(set(lab), key=lambda j: -rates[j]); mp = {j: i for i, j in enumerate(used)}
    with open(a.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for x, l in zip(alldata, lab):
            fh.write(f'{x[0]}\t{x[1]}\t{mp[l]}\n')
    print(f'k={k} used={len(used)} rates=' + ','.join(f'{rates[j]:.3f}' for j in used) + ' | ' + '; '.join(log), file=sys.stderr)

if __name__ == '__main__':
    main()
