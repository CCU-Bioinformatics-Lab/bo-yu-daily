"""M6 (2026-12-12b): M4 with sequential (ICM) updates so the assignment converges (M4 flips back and forth: 4/5 trees hit the 30-sweep cap).
Each SNV is reassigned in turn using the labels of its partners as updated so far in the sweep (rates, weights, relations recomputed per sweep);
stops when a sweep changes nothing (max 100 sweeps).
Based on M4: pair-aware per-SNV assignment after HP pre-clustering (classification EM, K fixed).
Start: haploclone's pre-cluster file. Each iteration:
  1. cluster rates r_k (own-HP VAF = CCF in 1+1, purity 1) and weights w_k from the current assignment;
  2. relation of each cluster pair: trunk (highest rate) is ancestor of all; for the others choose nested (higher rate = ancestor)
     or disjoint (siblings; needs r_i + r_j <= 1.05) by the summed pair log-likelihood of the SNV pairs currently between them;
  3. reassign every SNV: log w_k + binomial(own-HP alt | r_k) + sum over its read pairs of the multinomial log-lik of
     (n11, n10, n01, n00) given (k, cluster of partner, relation). Read model: a read from the HP comes from a random cell;
     p11 = f, p10 = r_x - f, p01 = r_y - f, p00 = 1 - r_x - r_y + f; f = r_x if same cluster, min(r) if nested, 0 if disjoint;
     probabilities floored at EPS (read errors / sampling).
Unphased SNVs with no alt read (snv_hp NA) use total counts at rate/2 and have no pairs.
usage: pairassign.py data_hp.tsv pairs.tsv precluster.tsv out.tsv [--no-pairs] [--iters 30]"""
import sys, csv, math, collections

EPS = 0.005
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


def lbin(a, n, p):
    p = min(max(p, 1e-4), 1 - 1e-4)
    return a * math.log(p) + (n - a) * math.log(1 - p)


def lpair(c, rx, ry, rel):
    """c = (n11, n10, n01, n00); rel in same / nested / disjoint."""
    f = rx if rel == 'same' else min(rx, ry) if rel == 'nested' else 0.0
    ps = [f, rx - f, ry - f, 1 - rx - ry + f]
    ps = [max(p, EPS) for p in ps]; z = sum(ps)
    return sum(n * math.log(p / z) for n, p in zip(c, ps))


def main():
    a = sys.argv[1:]
    use_pairs = '--no-pairs' not in a
    iters = int(a[a.index('--iters') + 1]) if '--iters' in a else 100
    data, pairs, pre, out = a[:4]
    obs = {}
    for r in tsv(data):
        h = r['snv_hp'].lower()
        if h == 'na': obs[r['mutation_id']] = (0, int(r['ref_counts']) + int(r['alt_counts']), 0.5)
        else: x = int(r[f'alt_{h}']); obs[r['mutation_id']] = (x, x + int(r[f'ref_{h}']), 1.0)
    asg = {r['mutation_id']: r['cluster_id'] for r in tsv(pre)}
    ks = sorted(set(asg.values()))
    nb = collections.defaultdict(list)
    if use_pairs:
        for r in tsv(pairs):
            i, j = r['mutation_i'], r['mutation_j']; c = tuple(int(r[k]) for k in ('n11', 'n10', 'n01', 'n00'))
            if i in obs and j in obs and sum(c):
                nb[i].append((j, c)); nb[j].append((i, (c[0], c[2], c[1], c[3])))
    for it in range(iters):
        rate = {}; w = {}
        for k in ks:
            ms = [m for m in asg if asg[m] == k]
            den = sum(obs[m][1] * obs[m][2] for m in ms)
            rate[k] = min(max(sum(obs[m][0] for m in ms) / den if den else 0.01, 0.005), 0.999)
            w[k] = max(len(ms), 0.5) / len(asg)
        trunk = max(ks, key=lambda k: rate[k])
        rel = {}
        for x in ks:
            for y in ks:
                if x == y: rel[(x, y)] = 'same'; continue
                if trunk in (x, y): rel[(x, y)] = 'nested'; continue
                if (y, x) in rel: rel[(x, y)] = rel[(y, x)]; continue
                lln = lld = 0.0
                for m in asg:
                    if asg[m] != x: continue
                    for o, c in nb[m]:
                        if asg[o] == y:
                            lln += lpair(c, rate[x], rate[y], 'nested'); lld += lpair(c, rate[x], rate[y], 'disjoint')
                rel[(x, y)] = 'disjoint' if (lld > lln and rate[x] + rate[y] <= 1.05) else 'nested'
        changed = 0
        for m, (x, n, f) in obs.items():
            best = None
            for k in ks:
                s = math.log(w[k]) + lbin(x, n, f * rate[k])
                for o, c in nb[m]:
                    s += lpair(c, rate[k], rate[asg[o]], rel[(k, asg[o])])
                if best is None or s > best[0]: best = (s, k)
            if best[1] != asg[m]: changed += 1; asg[m] = best[1]
        if changed == 0: break
    with open(out, 'w') as fo:
        fo.write('mutation_id\tsample_id\tcluster_id\n')
        for m in obs: fo.write(f'{m}\tS1\t{asg[m]}\n')
    sizes = collections.Counter(asg.values())
    print(f'iters {it + 1} rates', {k: round(rate[k], 3) for k in ks}, 'sizes', dict(sizes),
          'rel', {f'{x}-{y}': v for (x, y), v in rel.items() if x < y and v != 'same'})


if __name__ == '__main__':
    main()
