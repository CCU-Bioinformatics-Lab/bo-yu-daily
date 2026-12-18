"""M6c enumerates K^size states per connected group of SNVs; real clustered SNVs give groups of 14 (K=4: 268M states, 20 GB per process). Keep pairs in order of read count as long as the group stays <= 7 SNVs;
a dropped pair's reads fall back to the VAF term (M6 counts a read in pairs OR in VAF). Rewrites in/pairs.tsv, original kept as in/pairs_full.tsv. usage: python3 prune.py <W...>"""
import sys, os
cut = tot = big = 0
for W in sys.argv[1:]:
    F = W + '/in/pairs_full.tsv'
    if not os.path.exists(F): os.rename(W + '/in/pairs.tsv', F)
    H, *L = open(F).read().splitlines(); p = {}; sz = {}
    def f(x):
        p.setdefault(x, x); sz.setdefault(x, 1)
        while p[x] != x: x = p[x]
        return x
    R = [l.split('\t') for l in L]; keep = []
    for r in sorted(R, key=lambda r: -sum(map(int, r[3:7]))):
        a, b = f(r[0]), f(r[1])
        if a != b:
            if sz[a] + sz[b] > 7: continue
            p[a] = b; sz[b] += sz[a]
        keep.append('\t'.join(r))
    cut += len(R) - len(keep); tot += len(R); big += len(R) != len(keep); open(W + '/in/pairs.tsv', 'w').write('\n'.join([H] + keep) + '\n')
print(f'{len(sys.argv)-1} sets, {big} pruned, pairs dropped {cut}/{tot}')
