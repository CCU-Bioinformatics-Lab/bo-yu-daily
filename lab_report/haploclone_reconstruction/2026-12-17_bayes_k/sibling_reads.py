"""Evidence for line vs branch in K-right trees (arm w1): same-HP read pairs between the two TRUE subclones (c1 = higher CCF).
n11 = read with both SNVs (only possible on a line), hi = only the higher-CCF SNV, lo = only the lower-CCF SNV (only possible for siblings).
usage: python3 sibling_reads.py > sibling_reads.txt"""
import csv, collections, contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as S
tot = collections.Counter()
for (st, s), x in S.R['w1'].items():
    if x['kt'] != 3 or x['kc'] != 3 or x['ki'] != 3: continue
    W = S.O + ('fresh/' if st == 'fresh' else '') + 's' + s; I = W + '/in' if st == 'fresh' else S.D + f'pairs/s{s}/in'
    tc = {r['mutation_id']: r['clone'] for r in S.tsv(I + '/truth.tsv')}; cl = {r['mutation_id']: r['cluster_id'] for r in S.tsv(W + '/run_m2.precluster.tsv')}
    n = collections.Counter(tc[m] for m in cl); cc = {r['clone']: float(r['true_ccf']) for r in S.tsv(I + '/truth_tree.tsv') if r['parent'] != 'root'}
    hi, lo = sorted(sorted(cc, key=lambda c: -n[c])[:2], key=lambda c: -cc[c])
    np_ = b = h = l = sep = 0
    for r in S.tsv(W + '/tree/pairs.w1.tsv'):
        i, j, a, p, q = r['mutation_i'], r['mutation_j'], int(r['n11']), int(r['n10']), int(r['n01'])
        if {tc[i], tc[j]} != {hi, lo}: continue
        if tc[i] == lo: p, q = q, p
        if a + p + q: np_ += 1; b += a; h += p; l += q; sep += (cl[i] != cl[j]) * (a + l * 0 + q)
    ev = 'none' if b + l == 0 else 'yes'
    tot[(x['t'], 'ok' if x['ok'] else 'wrong', ev)] += 1
    print(st, s, x['t'], 'ok' if x['ok'] else 'WRONG', x['ccf'], '| pairs', np_, 'both', b, 'hi-only', h, 'lo-only', l, '| decisive reads with SNVs in different clusters', sep)
print(dict(tot))
