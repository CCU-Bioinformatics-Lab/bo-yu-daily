"""Attempt 18: oracle detectable clusters with own-HP counts vs total counts. For each true clone, its
SNVs (1+1 sites, alt > 0 under the respective counting) are grouped; CCF-adjacent groups are merged
while the merge lowers BIC (zero-truncated binomial; HP p = rate, base p = rate / 2 fitted on total
counts). Writes per-pair rows: CCF gap, whether HP / base keep the pair apart.
Usage: python3 hp_vs_base_oracle.py IN_DIR S0 S1 OUT.tsv"""
import csv, math, sys, collections
IN, a0, a1, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
def ll(pts):
    A = sum(a for a, d in pts); D = sum(d for a, d in pts); p = min(max(A / D, 1e-6), 1 - 1e-6)
    return sum(a * math.log(p) + (d - a) * math.log(1 - p) - math.log(1 - (1 - p) ** d) for a, d in pts)
def merge(groups):
    """groups: list of (ccf, pts) sorted by ccf desc; returns list of sets of original indices kept apart."""
    gs = [([i], g[1]) for i, g in enumerate(groups)]
    n = sum(len(g[1]) for g in groups); pen = 2 * math.log(max(n, 2))
    while len(gs) > 1:
        best = None
        for j in range(len(gs) - 1):
            gain = ll(gs[j][1] + gs[j + 1][1]) - ll(gs[j][1]) - ll(gs[j + 1][1]) + pen / 2
            if gain > 0 and (best is None or gain > best[0]): best = (gain, j)
        if best is None: break
        j = best[1]; gs[j:j + 2] = [(gs[j][0] + gs[j + 1][0], gs[j][1] + gs[j + 1][1])]
    lab = {}
    for k, (ids, _) in enumerate(gs):
        for i in ids: lab[i] = k
    return lab
rows = []
for s in range(a0, a1 + 1):
    t = list(csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t'))
    ccf = {r['clone']: float(r['true_ccf']) for r in t}
    clone = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t')}
    hp, tot = collections.defaultdict(list), collections.defaultdict(list)
    for r in csv.DictReader(open(f'{IN}/in{s}/data_hp.tsv'), delimiter='\t'):
        if not (r['cn_hp1'] == '1' and r['cn_hp2'] == '1'): continue
        c = clone.get(r['mutation_id'])
        if c is None or ccf.get(c, 0) <= 0: continue
        ta, td = int(r['alt_counts']), int(r['alt_counts']) + int(r['ref_counts'])
        if ta > 0 and td > 0: tot[c].append((ta, td))
        if r['snv_hp'] in ('HP1', 'HP2'):
            h = r['snv_hp'][-1]; a = int(r['alt_hp' + h]); d = a + int(r['ref_hp' + h])
            if a > 0 and d > 0: hp[c].append((a, d))
    order = sorted(ccf, key=lambda c: -ccf[c])
    order = [c for c in order if hp[c] and tot[c]]
    lh = merge([(ccf[c], hp[c]) for c in order]); lb = merge([(ccf[c], tot[c]) for c in order])
    for j in range(len(order) - 1):
        rows.append(dict(seed=s, ccf_hi=round(ccf[order[j]], 3), ccf_lo=round(ccf[order[j + 1]], 3),
                         gap=round(ccf[order[j]] - ccf[order[j + 1]], 3), n_lo=len(hp[order[j + 1]]),
                         hp_apart=int(lh[j] != lh[j + 1]), base_apart=int(lb[j] != lb[j + 1])))
w = csv.DictWriter(open(out, 'w'), rows[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(rows)
