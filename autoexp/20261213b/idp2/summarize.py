"""IDP2 summary: identifiable trees per K, VAF only vs VAF + pairs, realistic errors vs error-free (ident / idp).
usage: python3 summarize.py > summary.txt"""
import json, collections
D = '/bip8_disk/boyu114/autoexp_20261213b_data'
ld = lambda p: list(map(json.loads, open(p)))
V0 = {r['seed']: r for r in ld(f'{D}/ident/ident.jsonl')}
P0 = collections.defaultdict(dict)
for r in ld(f'{D}/idp/idp.jsonl'): P0[r['setting']][r['seed']] = r
P2 = collections.defaultdict(dict)
for r in ld(f'{D}/idp2/idp2.jsonl'): P2[r['setting']][r['seed']] = r
print('setting\tK\tn\tVAF_errfree\tVAF_E0.01\tpairs_errfree\tpairs_real\tL36e_errfree(eps only)\tgained_by_pairs(real)\tlost_by_pairs(real)\tR1_only_real')
for S in ('L36', 'L111'):
    V2 = {r['seed']: r for r in ld(f'{D}/idp2/ident2_{S}.jsonl')}
    for K in (3, 4, 5, 'all'):
        ss = [s for s in V2 if K == 'all' or V2[s]['K'] == K]
        f = lambda R: sum(R[s]['ident'] for s in ss if s in R)
        g = sum(P2[S][s]['ident'] and not V2[s]['ident'] for s in ss); l = sum(V2[s]['ident'] and not P2[S][s]['ident'] for s in ss)
        r1 = sum((not P2[S][s]['ident']) and all(q['p'] < 0.05 for q in P2[S][s]['pairs']) for s in ss)
        print(f"{S}\t{K}\t{len(ss)}\t{f(V0)}\t{f(V2)}\t{f(P0[S])}\t{f(P2[S])}\t{f(P0['L36e']) if S == 'L36' else '-'}\t{g}\t{l}\t{r1}")
print()
print('per-tree flips vs error-free (setting: VAF lost, VAF gained, pairs lost, pairs gained)')
for S in ('L36', 'L111'):
    V2 = {r['seed']: r for r in ld(f'{D}/idp2/ident2_{S}.jsonl')}
    c = [sum(V0[s]['ident'] and not V2[s]['ident'] for s in V2), sum(V2[s]['ident'] and not V0[s]['ident'] for s in V2),
         sum(P0[S][s]['ident'] and not P2[S][s]['ident'] for s in P2[S]), sum(P2[S][s]['ident'] and not P0[S][s]['ident'] for s in P2[S])]
    print(S, *c, sep='\t')
