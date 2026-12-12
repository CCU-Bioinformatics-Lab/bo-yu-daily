"""B1 (outer loop 1, B): caller-aware pre-clustering for the callable data (SNVs with total alt >= KMIN only).
A binomial mixture on own-HP (alt, depth) truncated at alt >= KMIN: P(x | n, r) / P(X >= KMIN | n, r). Soft EM from several starts
(quantiles + the haploclone pre-cluster rates), K = K_pre - 1 .. K_pre + 1 chosen by BIC; SNVs assigned by MAP. Unphased SNVs
(snv_hp NA; none in callable data) would use total counts at rate/2.
usage: trunc.py data_hp.tsv precluster.tsv out.tsv [KMIN=2] [--untruncated]"""
import sys, csv, math, random, collections

tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


def logbin(x, n, r):
    r = min(max(r, 1e-6), 1 - 1e-6)
    return math.lgamma(n + 1) - math.lgamma(x + 1) - math.lgamma(n - x + 1) + x * math.log(r) + (n - x) * math.log(1 - r)


def ltrunc(x, n, r, kmin, trunc):
    l = logbin(x, n, r)
    if not trunc or kmin <= 0: return l
    below = sum(math.exp(logbin(j, n, r)) for j in range(min(kmin, n + 1)))
    return l - math.log(max(1 - below, 1e-300))


def fit(obs, rates, kmin, trunc, iters=200):
    K = len(rates); w = [1 / K] * K; r = list(rates); ll = None
    for _ in range(iters):
        R = []; tot = 0.0
        for x, n, f in obs:
            lp = [math.log(w[k]) + ltrunc(x, n, f * r[k], kmin, trunc) for k in range(K)]
            m = max(lp); s = sum(math.exp(v - m) for v in lp); tot += m + math.log(s)
            R.append([math.exp(v - m) / s for v in lp])
        w = [max(sum(q[k] for q in R) / len(obs), 1e-6) for k in range(K)]
        new = []
        for k in range(K):  # rate update: maximise weighted truncated likelihood by golden-section on [0.001, 0.999]
            g = lambda rr: sum(q[k] * ltrunc(x, n, f * rr, kmin, trunc) for q, (x, n, f) in zip(R, obs))
            a, b = 0.001, 0.999
            for _ in range(40):
                c, d = b - 0.618 * (b - a), a + 0.618 * (b - a)
                if g(c) > g(d): b = d
                else: a = c
            new.append((a + b) / 2)
        r = new
        if ll is not None and abs(tot - ll) < 1e-6: break
        ll = tot
    return tot, r, w, R


def main():
    a = sys.argv[1:]; trunc = '--untruncated' not in a; a = [x for x in a if not x.startswith('--')]
    data, pre, out = a[:3]; kmin = int(a[3]) if len(a) > 3 else 2
    names, obs = [], []
    for r in tsv(data):
        h = r['snv_hp'].lower()
        if h == 'na': names.append(r['mutation_id']); obs.append((int(r['alt_counts']), int(r['alt_counts']) + int(r['ref_counts']), 0.5))
        else: x = int(r[f'alt_{h}']); names.append(r['mutation_id']); obs.append((x, x + int(r[f'ref_{h}']), 1.0))
    pc = {r['mutation_id']: r['cluster_id'] for r in tsv(pre)}
    groups = collections.defaultdict(list)
    for m, (x, n, f) in zip(names, obs): groups[pc[m]].append(x / max(n * f, 1))
    pre_rates = sorted((sum(v) / len(v) for v in groups.values()), reverse=True)
    vafs = sorted(x / max(n * f, 1) for x, n, f in obs)
    best = None; rng = random.Random(1)
    for K in range(max(1, len(pre_rates) - 1), len(pre_rates) + 2):
        starts = [[vafs[int((i + 0.5) / K * (len(vafs) - 1))] for i in range(K)]]
        if K == len(pre_rates): starts.append(pre_rates)
        for _ in range(3): starts.append(sorted(rng.uniform(0.01, 1) for _ in range(K)))
        for st in starts:
            ll, r, w, R = fit(obs, st, kmin, trunc)
            bic = -2 * ll + (2 * K - 1) * math.log(len(obs))
            if best is None or bic < best[0]: best = (bic, K, r, w, R)
    bic, K, r, w, R = best
    asg = [max(range(K), key=lambda k: q[k]) for q in R]
    used = sorted(set(asg), key=lambda k: -r[k]); lab = {k: i for i, k in enumerate(used)}
    with open(out, 'w') as fo:
        fo.write('mutation_id\tsample_id\tcluster_id\n')
        for m, k in zip(names, asg): fo.write(f'{m}\tS1\t{lab[k]}\n')
    print('K', len(used), 'rates', [round(r[k], 3) for k in used], 'sizes', [asg.count(k) for k in used], 'pre_rates', [round(x, 3) for x in pre_rates])


if __name__ == '__main__':
    main()
