"""HP-aware SNV pre-clustering for haploclone (autoexp 2026-12-08).

Each SNV sits on one haplotype (snv_hp). With copy number 1+1 and purity p, the alt fraction among
reads of that haplotype is CCF * p (multiplicity 1 of 1 copy) -- twice the resolution of total VAF.
Fit a K-component binomial mixture on (alt_hp, depth_hp) by EM for K = 1..KMAX, pick K by BIC,
merge components whose rates differ by < MERGE, write a haploclone cluster file.

Usage: python3 -I hp_precluster.py data_hp.tsv out_clusters.tsv [--kmax 8] [--merge 0.0]
"""
import argparse, csv, math, sys

def load(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    out = []
    for r in rows:
        hp = r["snv_hp"]
        if hp == "HP1":
            a, d = int(r["alt_hp1"]), int(r["alt_hp1"]) + int(r["ref_hp1"])
        elif hp == "HP2":
            a, d = int(r["alt_hp2"]), int(r["alt_hp2"]) + int(r["ref_hp2"])
        else:  # unphased: fall back to total VAF doubled
            a, d = int(r["alt_counts"]), int(r["alt_counts"]) + int(r["ref_counts"])
        out.append((r["mutation_id"], r["sample_id"], a, d))
    return out

TRUNC = False

def lbin(a, d, p):
    p = min(max(p, 1e-6), 1 - 1e-6)
    ll = a * math.log(p) + (d - a) * math.log(1 - p)
    if TRUNC:  # zero-truncated: only SNVs with alt > 0 are fitted
        ll -= math.log(1 - (1 - p) ** d)
    return ll

def em(data, k, iters=200, seed_rates=None):
    try:
        import numpy  # noqa: F401
        return em_np(data, k, iters, seed_rates)
    except ImportError:
        return em_py(data, k, iters, seed_rates)

def em_np(data, k, iters=200, seed_rates=None):
    import numpy as np
    a = np.array([x[2] for x in data], float); d = np.array([x[3] for x in data], float)
    n = len(data)
    rates = list(seed_rates or sorted(a / d)[:: max(1, n // k)][:k])
    while len(rates) < k:
        rates.append(0.5)
    r = np.array(rates, float); w = np.full(k, 1 / k)
    ll_old = -1e300
    for _ in range(iters):
        p = np.clip(r, 1e-6, 1 - 1e-6)
        L = a[:, None] * np.log(p) + (d - a)[:, None] * np.log(1 - p)
        if TRUNC:
            L -= np.log(1 - (1 - p) ** d[:, None])
        L += np.log(w + 1e-300)
        m = L.max(1, keepdims=True)
        s = m[:, 0] + np.log(np.exp(L - m).sum(1))
        ll = s.sum()
        resp = np.exp(L - s[:, None])
        w = resp.sum(0) / n
        den = (resp * d[:, None]).sum(0)
        r = np.where(den > 0, (resp * a[:, None]).sum(0) / np.where(den > 0, den, 1), 0.5)
        if ll - ll_old < 1e-6:
            break
        ll_old = ll
    return ll, list(r), list(w), resp.tolist()

def em_py(data, k, iters=200, seed_rates=None):
    n = len(data)
    rates = seed_rates or sorted(a / d for _, _, a, d in data if d)[:: max(1, n // k)][:k]
    while len(rates) < k:
        rates.append(0.5)
    w = [1 / k] * k
    ll_old = -1e300
    for _ in range(iters):
        resp, ll = [], 0.0
        for _, _, a, d in data:
            lp = [math.log(w[j] + 1e-300) + lbin(a, d, rates[j]) for j in range(k)]
            m = max(lp)
            s = m + math.log(sum(math.exp(x - m) for x in lp))
            ll += s
            resp.append([math.exp(x - s) for x in lp])
        for j in range(k):
            rj = sum(r[j] for r in resp)
            w[j] = rj / n
            num = sum(r[j] * a for r, (_, _, a, d) in zip(resp, data))
            den = sum(r[j] * d for r, (_, _, a, d) in zip(resp, data))
            rates[j] = num / den if den else 0.5
        if ll - ll_old < 1e-6:
            break
        ll_old = ll
    return ll, rates, w, resp

ICL = False
AIC = False

RESTARTS = 0

def fit(data, kmax):
    import random
    rng = random.Random(0)
    best = None
    n = len(data)
    vafs = sorted(a / d for _, _, a, d in data if d)
    uniq = sorted(set(round(v, 3) for v in vafs))
    for k in range(1, kmax + 1):
        # quantile seeding of rates; with RESTARTS also quantiles of distinct values and random starts
        starts = [[vafs[int((i + 0.5) * len(vafs) / k)] for i in range(k)]]
        if RESTARTS:
            starts.append([uniq[int((i + 0.5) * len(uniq) / k)] for i in range(k)])
            starts += [sorted(rng.uniform(0.01, 1.0) for _ in range(k)) for _ in range(RESTARTS)]
        ll, rates, w, resp = max((em(data, k, seed_rates=list(s)) for s in starts), key=lambda x: x[0])
        bic = -2 * ll + (2 * k - 1) * (2 if AIC else math.log(n))
        if ICL:  # integrated completed likelihood: add 2 x classification entropy
            bic += -2 * sum(r * math.log(r) for rr in resp for r in rr if r > 0)
        if best is None or bic < best[0]:
            best = (bic, k, rates, w, resp)
    return best

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_hp"); ap.add_argument("out")
    ap.add_argument("--kmax", type=int, default=8)
    ap.add_argument("--merge", type=float, default=0.0)
    ap.add_argument("--zero-trunc", action="store_true",
                    help="fit on SNVs with HP alt > 0 (zero-truncated); assign alt = 0 SNVs afterwards")
    ap.add_argument("--restarts", type=int, default=0, help="extra EM starts per K (distinct-value quantiles + random)")
    ap.add_argument("--aic", action="store_true", help="choose K by AIC instead of BIC")
    ap.add_argument("--icl", action="store_true", help="choose K by ICL instead of BIC")
    a = ap.parse_args()
    global TRUNC, ICL, RESTARTS, AIC
    alldata = load(a.data_hp)
    data = [x for x in alldata if x[2] > 0] if a.zero_trunc else alldata
    TRUNC = a.zero_trunc
    ICL = a.icl
    RESTARTS = a.restarts
    AIC = a.aic
    bic, k, rates, w, resp = fit(data, a.kmax)
    if a.zero_trunc:
        TRUNC = False  # assign every SNV (incl. alt = 0) by the untruncated posterior
        data = alldata
        resp = [[math.log(w[j] + 1e-300) + lbin(x[2], x[3], rates[j]) for j in range(k)] for x in data]
    label = [max(range(k), key=lambda j: r[j]) for r in resp]
    used = sorted(set(label), key=lambda j: -rates[j])
    # optional merge of close rates
    cid, last_rate, mapping = -1, None, {}
    for j in used:
        if last_rate is None or last_rate - rates[j] >= a.merge:
            cid += 1; last_rate = rates[j]
        mapping[j] = cid
    with open(a.out, "w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t")
        wr.writerow(["mutation_id", "sample_id", "cluster_id"])
        for (m, s, _, _), l in zip(data, label):
            wr.writerow([m, s, mapping[l]])
    print(f"k={k} used={len(set(mapping.values()))} rates=" +
          ",".join(f"{rates[j]:.3f}" for j in used) + " sizes=" +
          ",".join(str(label.count(j)) for j in used), file=sys.stderr)

if __name__ == "__main__":
    main()
