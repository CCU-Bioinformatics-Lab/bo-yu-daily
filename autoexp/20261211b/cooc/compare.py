#!/usr/bin/env python3
"""Compare FC (per density cfg) with the baselines (base cfg) on the same trees (autoexp 20261211b second line).
usage: compare.py <grid dir> <offs comma> <scen comma> <purities comma> <densities comma> <FC feature> [baselines comma]
Checks data.tsv identical (md5) between base and FC cfg for each seed. Per scenario x purity x density x feature:
trees, count_ok, detect_ok (k_pre == k_detect), oracle_ok (k_pre == k_oracle; NA for cnwgd (not cnwgdL) where k_oracle is undefined:
no 1-copy haplotype), over, under, trunk_split, pure_all/n_all, tree_exact. Then McNemar (detect_ok and oracle_ok) and sign test
(pure subclones per tree) of FC vs each baseline, pooled over everything given. Also pairs/SNV (pairs.tsv rows / 1000 SNVs) and
pairs with >= 8 reads per SNV."""
import csv, sys, os, hashlib, functools, collections
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b')
from score_clusters import k_oracle
G, offs, scen, pur, dens, FC = sys.argv[1], sys.argv[2].split(','), sys.argv[3].split(','), sys.argv[4].split(','), sys.argv[5].split(','), sys.argv[6]
BASES = (sys.argv[7] if len(sys.argv) > 7 else 'F0b,F1,F0m2,F1m2').split(',')
BANDS = ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8']
md5 = lambda p: hashlib.md5(open(p, 'rb').read()).hexdigest() if os.path.exists(p) else None
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


def binom_p(k, n):
    if n == 0: return 1.0
    k = min(k, n - k); return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)


@functools.lru_cache(None)
def ko(IN, s):
    try: return k_oracle(IN, s)
    except Exception: return None


def load(W, F):
    f = f'{W}/{F}/score.tsv'
    return {r['seed']: r for r in tsv(f) if r['k_pre'] != 'NA'} if os.path.exists(f) else {}


print('scen\tpur\tdens\tpairs_per_snv\tpairs8_per_snv\tfeat\ttrees\tcount_ok\tdetect_ok\toracle_ok\tover\tunder\ttrunk_split\tpure_all\tn_all\ttree_exact')
pool = collections.defaultdict(list)  # (scen, dens, base) -> list of (fc_row_metrics, base_row_metrics)
for sc in scen:
    for p in pur:
        for D in dens:
            per = collections.defaultdict(list); npair = []; np8 = []
            for O in offs:
                Wb = f'{G}/cooc_{sc}_p{p}_base_o{O}'; Wf = f'{G}/cooc_{sc}_p{p}_d{D}_o{O}'
                Sb = {F: load(Wb, F) for F in BASES}; Sf = load(Wf, FC)
                for s, rf in Sf.items():
                    if md5(f'{Wb}/in/in{s}/data.tsv') != md5(f'{Wf}/in/in{s}/data.tsv'):
                        print(f'# md5 mismatch {sc} {p} {D} {s}', file=sys.stderr); continue
                    if os.path.exists(f'{Wf}/in/in{s}/pairs.tsv'):
                        pr = tsv(f'{Wf}/in/in{s}/pairs.tsv'); npair.append(len(pr) / 1000)
                        np8.append(sum(sum(int(q[k]) for k in ('n11', 'n10', 'n01', 'n00')) >= 8 for q in pr) / 1000)
                    k = None if sc == 'cnwgd' else ko(f'{Wb}/in', int(s))
                    rows = {FC: rf, **{F: Sb[F].get(s) for F in BASES}}
                    if any(v is None for v in rows.values()): continue
                    met = {}
                    for F, r in rows.items():
                        m = {c: int(r[c]) for c in ('count_ok', 'detect_ok', 'over', 'under', 'trunk_split', 'tree_exact')}
                        m['oracle_ok'] = None if k is None else int(int(r['k_pre']) == k)
                        m['pure_all'] = sum(int(r[f'pure_{b}']) for b in BANDS); m['n_all'] = sum(int(r[f'n_{b}']) for b in BANDS)
                        met[F] = m; per[F].append(m)
                    for F in BASES: pool[(sc, D, F)].append((met[FC], met[F])); pool[('ALL', D, F)].append((met[FC], met[F]))
            pps = f'{sum(npair) / len(npair):.3f}' if npair else 'NA'; pp8 = f'{sum(np8) / len(np8):.3f}' if np8 else 'NA'
            for F in BASES + [FC]:
                M = per[F]
                if not M: continue
                tot = lambda c: sum(m[c] for m in M)
                ov = [m['oracle_ok'] for m in M if m['oracle_ok'] is not None]
                oo = f'{sum(ov)}/{len(ov)}' if ov else 'NA'
                print('\t'.join(map(str, [sc, p, D, pps, pp8, F, len(M), tot('count_ok'), tot('detect_ok'), oo, tot('over'), tot('under'),
                                          tot('trunk_split'), tot('pure_all'), tot('n_all'), tot('tree_exact')])))
print()
print('# paired: FC vs baseline (pooled over purities and offsets). detect_ok / oracle_ok: FC-only vs base-only, McNemar p; pure: trees with more pure subclones FC vs base, sign p')
for key, L in sorted(pool.items()):
    sc, D, F = key
    out = [f'{sc}\td{D}\t{FC} vs {F}\ttrees {len(L)}']
    for c in ('detect_ok', 'oracle_ok', 'count_ok'):
        Lc = [(a, x) for a, x in L if a[c] is not None]
        if not Lc: out.append(f'{c} NA'); continue
        b = sum(bool(a[c] and not x[c]) for a, x in Lc); cc = sum(bool(x[c] and not a[c]) for a, x in Lc)
        out.append(f'{c} {b} vs {cc} p {binom_p(b, b + cc):.2g}')
    w = sum(a['pure_all'] > x['pure_all'] for a, x in L); l = sum(a['pure_all'] < x['pure_all'] for a, x in L)
    out.append(f'pure {w} vs {l} p {binom_p(l, w + l):.2g}')
    print('\t'.join(out))
