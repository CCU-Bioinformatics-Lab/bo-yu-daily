"""M5 (2026-12-12b): M4's pair-aware classification EM plus cluster splitting (explore candidate B).
After M4 converges, for each non-trunk cluster try a split into two (three starts: lower / upper VAF half, and the lower-VAF member of
each discordant within-cluster read pair), rerun the EM, and keep the best split if the total log-likelihood
(VAF binomial + pair multinomial, each pair once) gains more than log(n SNVs) (BIC, 2 extra parameters). Repeat until no split is kept
or K = KMAX; a kept split needs every cluster >= MINSIZE SNVs. Same read model and EPS as m4/pairassign.py.
usage: pairsplit.py data_hp.tsv pairs.tsv precluster.tsv out.tsv"""
import sys, math, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b/m4')
from pairassign import tsv, lbin, lpair

KMAX = 5
MINSIZE = 5   # each cluster of a kept split needs >= MINSIZE SNVs (fixed before the full run; not tuned)


def load(data, pairs):
    obs = {}
    for r in tsv(data):
        h = r['snv_hp'].lower()
        if h == 'na': obs[r['mutation_id']] = (0, int(r['ref_counts']) + int(r['alt_counts']), 0.5)
        else: x = int(r[f'alt_{h}']); obs[r['mutation_id']] = (x, x + int(r[f'ref_{h}']), 1.0)
    nb = collections.defaultdict(list); plist = []
    for r in tsv(pairs):
        i, j = r['mutation_i'], r['mutation_j']; c = tuple(int(r[k]) for k in ('n11', 'n10', 'n01', 'n00'))
        if i in obs and j in obs and sum(c):
            nb[i].append((j, c)); nb[j].append((i, (c[0], c[2], c[1], c[3]))); plist.append((i, j, c))
    return obs, nb, plist


def params(obs, asg, ks):
    rate, w = {}, {}
    for k in ks:
        ms = [m for m in asg if asg[m] == k]; den = sum(obs[m][1] * obs[m][2] for m in ms)
        rate[k] = min(max(sum(obs[m][0] for m in ms) / den if den else 0.01, 0.005), 0.999)
        w[k] = max(len(ms), 0.5) / len(asg)
    return rate, w


def relations(asg, ks, rate, nb):
    trunk = max(ks, key=lambda k: rate[k]); rel = {}
    for x in ks:
        for y in ks:
            if x == y: rel[(x, y)] = 'same'
            elif trunk in (x, y): rel[(x, y)] = 'nested'
            elif (y, x) in rel: rel[(x, y)] = rel[(y, x)]
            else:
                lln = lld = 0.0
                for m in asg:
                    if asg[m] != x: continue
                    for o, c in nb[m]:
                        if asg[o] == y: lln += lpair(c, rate[x], rate[y], 'nested'); lld += lpair(c, rate[x], rate[y], 'disjoint')
                rel[(x, y)] = 'disjoint' if (lld > lln and rate[x] + rate[y] <= 1.05) else 'nested'
    return rel


def em(obs, nb, asg, iters=30):
    for _ in range(iters):
        ks = sorted(set(asg.values())); rate, w = params(obs, asg, ks); rel = relations(asg, ks, rate, nb)
        new = {}
        for m, (x, n, f) in obs.items():
            new[m] = max(ks, key=lambda k: math.log(w[k]) + lbin(x, n, f * rate[k]) + sum(lpair(c, rate[k], rate[asg[o]], rel[(k, asg[o])]) for o, c in nb[m]))
        ch = sum(new[m] != asg[m] for m in asg); asg = new
        if ch == 0: break
    return asg


def total_ll(obs, plist, asg):
    ks = sorted(set(asg.values())); rate, w = params(obs, asg, ks); rel = relations(asg, ks, rate, {m: [] for m in obs} if not plist else nbmap(plist))
    s = sum(math.log(w[asg[m]]) + lbin(x, n, f * rate[asg[m]]) for m, (x, n, f) in obs.items())
    s += sum(lpair(c, rate[asg[i]], rate[asg[j]], rel[(asg[i], asg[j])]) for i, j, c in plist)
    return s


_nb_cache = {}
def nbmap(plist):
    key = id(plist)
    if key not in _nb_cache:
        nb = collections.defaultdict(list)
        for i, j, c in plist: nb[i].append((j, c)); nb[j].append((i, (c[0], c[2], c[1], c[3])))
        _nb_cache[key] = nb
    return _nb_cache[key]


def main():
    data, pairs, pre, out = sys.argv[1:5]
    obs, nb, plist = load(data, pairs)
    asg = em(obs, nb, {r['mutation_id']: r['cluster_id'] for r in tsv(pre)})
    pen = math.log(len(obs)); log = []
    while len(set(asg.values())) < KMAX:
        base = total_ll(obs, plist, asg); ks = sorted(set(asg.values())); rate, _ = params(obs, asg, ks)
        trunk = max(ks, key=lambda k: rate[k]); best = None; new = f'n{len(ks)}'
        for k in ks:
            if k == trunk: continue
            ms = [m for m in asg if asg[m] == k]
            if len(ms) < 2: continue
            v = sorted(ms, key=lambda m: obs[m][0] / max(obs[m][1] * obs[m][2], 1)); half = set(v[:len(v) // 2])
            disc = set()
            for m in ms:
                for o, c in nb[m]:
                    if asg[o] == k and (c[1] + c[2]) > 0:
                        a, b = (m, o) if obs[m][0] / max(obs[m][1], 1) < obs[o][0] / max(obs[o][1], 1) else (o, m); disc.add(a)
            for start in (half, set(v) - half, disc):
                if not start or len(start) == len(ms): continue
                a2 = em(obs, nb, {m: (new if m in start else c) for m, c in asg.items()})
                if len(set(a2.values())) <= len(ks) or min(collections.Counter(a2.values()).values()) < MINSIZE: continue
                ll = total_ll(obs, plist, a2)
                if best is None or ll > best[0]: best = (ll, a2, k)
        if best is None or best[0] - base <= pen: break
        log.append(f'split {best[2]} gain {best[0] - base:.1f}'); asg = best[1]
    with open(out, 'w') as fo:
        fo.write('mutation_id\tsample_id\tcluster_id\n')
        for m in obs: fo.write(f'{m}\tS1\t{asg[m]}\n')
    ks = sorted(set(asg.values())); rate, _ = params(obs, asg, ks)
    print('K', len(ks), {k: round(rate[k], 3) for k in ks}, dict(collections.Counter(asg.values())), '; '.join(log))


if __name__ == '__main__':
    main()
