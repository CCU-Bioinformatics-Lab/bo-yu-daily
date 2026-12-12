"""Split haploclone pre-clusters with read-pair evidence (prototype, 2026-12-12; rules fixed before running).
Evidence pair: both SNVs in the same pre-cluster, >= 2 reads carrying exactly one of the two (n10 + n01 >= 2).
Direction: n11 >= 1 and only n10 -> SNV i is above (ancestor of) j; only n01 -> j above i; otherwise (both, or no 11) the two
are different clones and the one with the higher own-HP VAF goes to the upper group. Seeds in both groups are dropped.
The rest of the cluster is assigned by own-HP VAF with 1-D 2-means started at the seed means, seeds fixed.
A split is kept only if both groups have >= MIN SNVs (default 10); at most one split per cluster.
usage: split_pairs.py precluster.tsv data_hp.tsv pairs.tsv out.tsv [MIN]"""
import csv, sys
pre, data, pairs, out = sys.argv[1:5]; MIN = int(sys.argv[5]) if len(sys.argv) > 5 else 10
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
cl = {r['mutation_id']: r['cluster_id'] for r in tsv(pre)}
vaf = {}
for r in tsv(data):
    h = r['snv_hp']
    if h in ('HP1', 'HP2'):
        a = int(r['alt_hp' + h[-1]]); d = a + int(r['ref_hp' + h[-1]])
        vaf[r['mutation_id']] = a / d if d else 0.0
up, dn = {}, {}
for p in tsv(pairs):
    i, j = p['mutation_i'], p['mutation_j']
    if i not in cl or j not in cl or cl[i] != cl[j]: continue
    n11, n10, n01 = int(p['n11']), int(p['n10']), int(p['n01'])
    if n10 + n01 < 2: continue
    if n11 >= 1 and n10 >= 1 and n01 == 0: a, b = i, j
    elif n11 >= 1 and n01 >= 1 and n10 == 0: a, b = j, i
    else: a, b = (i, j) if vaf.get(i, 0) >= vaf.get(j, 0) else (j, i)
    up.setdefault(cl[a], set()).add(a); dn.setdefault(cl[a], set()).add(b)
new = dict(cl); nxt = max(int(c) for c in cl.values()) + 1; log = []
for c in sorted(set(up) | set(dn), key=int):
    A, B = up.get(c, set()), dn.get(c, set()); both = A & B; A, B = {m for m in A - both if m in vaf}, {m for m in B - both if m in vaf}  # seeds need an own-HP VAF
    if not A or not B: log.append(f'cluster {c}: seeds conflict, kept'); continue
    mem = [m for m in cl if cl[m] == c and m in vaf]
    ma = sum(vaf[m] for m in A) / len(A); mb = sum(vaf[m] for m in B) / len(B)
    for _ in range(50):
        ga = [m for m in mem if m in A or (m not in B and abs(vaf[m] - ma) <= abs(vaf[m] - mb))]
        gb = [m for m in mem if m not in ga]
        na = sum(vaf[m] for m in ga) / len(ga); nb = sum(vaf[m] for m in gb) / len(gb) if gb else mb
        if (na, nb) == (ma, mb): break
        ma, mb = na, nb
    if len(ga) >= MIN and len(gb) >= MIN:
        for m in gb: new[m] = str(nxt)
        log.append(f'cluster {c}: split {len(ga)} + {len(gb)} (VAF {ma:.2f} vs {mb:.2f}, seeds {len(A)}+{len(B)})'); nxt += 1
    else: log.append(f'cluster {c}: too small after assignment ({len(ga)} + {len(gb)}), kept')
with open(out, 'w') as f:
    f.write('mutation_id\tsample_id\tcluster_id\n')
    for m, c in cl.items(): f.write(f'{m}\tS1\t{new[m]}\n')
print('\n'.join(log) or 'no evidence pairs inside clusters')
