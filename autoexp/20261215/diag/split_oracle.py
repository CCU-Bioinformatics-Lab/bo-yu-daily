"""Oracle intermediate for the mainstream split test (autoexp 20261215 main line).
For every true clone pair merged by <arm> (from diag.py's rule), with TRUE labels, collect the same-HP pairs (pairs.tsv)
between an SNV of clone a and an SNV of clone b. Reports per merged pair: n pairs, reads, directional counts
(n10 = a alt / b ref, n01 = a ref / b alt, oriented so a = ancestor when parent-child), and the pooled log-LR
'nested (true CCFs) vs same clone' with read error eps (alt->ref) and eps2 (ref->alt) for the reads with >=1 alt.
Model per read given >=1 alt among (a,b): same clone -> pattern 11 w.p. (1-e)^2, 10/01 each e(1-e) (renormalised);
nested a>b -> P(b absent | a present) = g = (ccf_a-ccf_b)/ccf_a; 10 gets g extra mass.
usage: python3 split_oracle.py <set_dir> <seed0> <arm> [eps]"""
import sys, csv, math, collections
D, S0, A = sys.argv[1], int(sys.argv[2]), sys.argv[3]
e = float(sys.argv[4]) if len(sys.argv) > 4 else 0.014
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
out = collections.Counter(); lines = []
for s in range(S0, S0 + 120):
    W = f'{D}/s{s}'
    try:
        tr = tsv(f'{W}/in/truth.tsv'); tt = tsv(f'{W}/in/truth_tree.tsv'); pr = tsv(f'{W}/{A}_map.tsv'); pp = tsv(f'{W}/in/pairs.tsv')
    except FileNotFoundError:
        continue
    par = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
    tc = {r['mutation_id']: r['clone'] for r in tr}; pc = {r['mutation_id']: r['clone_id'] for r in pr}
    cross = collections.Counter((tc[m], pc[m]) for m in tc if m in pc)
    to_pred = {}
    for (c, p), n in cross.items():
        if n > cross.get((c, to_pred.get(c)), -1): to_pred[c] = p
    groups = collections.defaultdict(list)
    for c, p in to_pred.items(): groups[p].append(c)
    for p, cs in groups.items():
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                a, b = cs[i], cs[j]
                if par.get(a) == b: a, b = b, a
                if par.get(b) != a: continue  # parent-child only
                g = max(0.0, (ccf[a] - ccf[b]) / ccf[a])
                n10 = n01 = n11 = npair = 0; llr = 0.0
                for r in pp:
                    x, y = tc.get(r['mutation_i']), tc.get(r['mutation_j'])
                    if {x, y} != {a, b}: continue
                    c11, c10, c01 = int(r['n11']), int(r['n10']), int(r['n01'])
                    if x == b: c10, c01 = c01, c10
                    npair += 1; n11 += c11; n10 += c10; n01 += c01
                    q = (1 - e) ** 2; m = e * (1 - e); z0 = q + 2 * m
                    s11, s10, s01 = q / z0, m / z0, m / z0
                    # nested: a present, b absent w.p. g -> pattern 10 (a alt, b ref) up to error
                    t11, t10, t01 = (1 - g) * q, (1 - g) * m + g * (1 - e) * (1 - e), (1 - g) * m + g * e * e
                    z1 = t11 + t10 + t01; t11, t10, t01 = t11 / z1, t10 / z1, t01 / z1
                    llr += c11 * math.log(t11 / s11) + c10 * math.log(t10 / s10) + c01 * math.log(t01 / s01)
                lines.append(f's{s}\tgap {ccf[a]-ccf[b]:.3f}\tsizes {sum(v == a for v in tc.values())}/{sum(v == b for v in tc.values())}\tpairs {npair}\tn11 {n11} n10 {n10} n01 {n01}\t2LLR {2*llr:.1f}')
                out['merged_pc'] += 1; out['with_pairs'] += npair > 0; out['2LLR>6'] += 2 * llr > 6; out['2LLR>2'] += 2 * llr > 2
print('\n'.join(lines)); print('summary', dict(out))
