"""Summarise idp.jsonl vs ident.jsonl (VAF-only).
usage: python3 summarize.py [idp.jsonl] [ident.jsonl] > summary.txt"""
import json, sys, collections
D = '/bip8_disk/boyu114/autoexp_20261213b_data'
fp = sys.argv[1] if len(sys.argv) > 1 else f'{D}/idp/idp.jsonl'
fv = sys.argv[2] if len(sys.argv) > 2 else f'{D}/ident/ident.jsonl'
V = {r['seed']: r for r in map(json.loads, open(fv))}
P = collections.defaultdict(dict)
for r in map(json.loads, open(fp)): P[r['setting']][r['seed']] = r
print('setting\tK\tn\tVAF-only\tVAF+pairs\tgained\tlost\tmean_pairs')
for S in ('L20', 'L36', 'L36e', 'L111'):
    R = P.get(S, {})
    for K in (3, 4, 5, 'all'):
        ss = [s for s in R if K == 'all' or R[s]['K'] == K]
        v = sum(V[s]['ident'] for s in ss); p = sum(R[s]['ident'] for s in ss)
        g = sum(R[s]['ident'] and not V[s]['ident'] for s in ss); l = sum(V[s]['ident'] and not R[s]['ident'] for s in ss)
        mp = sum(R[s]['npairs'] for s in ss) / max(len(ss), 1)
        print(f'{S}\t{K}\t{len(ss)}\t{v}\t{p}\t{g}\t{l}\t{mp:.0f}')
print()
# merge-level: VAF-only not rejected (p>=0.05) -> pairs rejected?
print('setting\tVAF-unrejected merges\trejected with pairs\t(anc/unrel rejected of anc/unrel)\ttrees blocked by R1 only after pairs')
for S in ('L20', 'L36', 'L36e', 'L111'):
    R = P.get(S, {}); tot = rej = 0; rel = collections.Counter(); relr = collections.Counter(); r1only = 0
    for s, r in R.items():
        vp = {(q['i'], q['j']): q for q in V[s]['pairs']}
        for q in r['pairs']:
            if vp[(q['i'], q['j'])]['p'] >= 0.05:
                tot += 1; rel[q['rel']] += 1
                if q['p'] < 0.05: rej += 1; relr[q['rel']] += 1
        if not r['ident'] and all(q['p'] < 0.05 for q in r['pairs']): r1only += 1
    print(f"{S}\t{tot}\t{rej}\t(anc {relr['anc']}/{rel['anc']}, unrel {relr['unrel']}/{rel['unrel']})\t{r1only}")
print()
print('merges unrejected by VAF, detail per setting: seed K i j ci cj gap rel n_i n_j n_ij n_in n_one p_vaf p_pairs')
for S in ('L20', 'L36', 'L36e', 'L111'):
    R = P.get(S, {})
    for s in sorted(R):
        r = R[s]; vp = {(q['i'], q['j']): q for q in V[s]['pairs']}; n = dict(zip(r['clones'], r['n']))
        for q in r['pairs']:
            if vp[(q['i'], q['j'])]['p'] >= 0.05:
                print(S, s, r['K'], q['i'], q['j'], f"{q['ci']:.3f} {q['cj']:.3f} {abs(q['ci']-q['cj']):.3f}", q['rel'],
                      n[q['i']], n[q['j']], q['n_ij'], q['n_in'], q['n_one'], vp[(q['i'], q['j'])]['p'],
                      round(q['p'], 3), 'REJ' if q['p'] < 0.05 else '-', sep='\t')
