"""x_pair extra checks: pattern mix by real layer combo, close (<=50 bp) truncal pairs, pairs with n_tot > own depth,
HP-NA rate real vs sim. usage: python3 extra.py"""
import csv, glob, collections as co
B = '/bip8_disk/boyu114/hg008_haploclone'; SIM = '/bip8_disk/boyu114/autoexp_20261214_data/tune/ontbad'
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
D = {r['mutation_id']: r for r in rd(f'{B}/c4/data_hp.tsv')}; lab = {r['mutation_id']: r['layer'] for r in rd(f'{B}/input/labels.tsv')}
P = rd(f'{B}/c4/pairs.tsv')
def pos(m): c, p = m.rsplit('_', 3)[:2]; return c, int(p)
def own(r):
    h = r['snv_hp']
    if h not in ('HP1', 'HP2'): return None
    o = 'hp1' if h == 'HP1' else 'hp2'; return int(r['ref_' + o]), int(r['alt_' + o])
def mix(rows):
    n = len(rows); R = [sum(x) for x in rows]; tr = sum(R)
    return dict(pairs=n, reads=tr, pure11=round(sum(x[0] == t for x, t in zip(rows, R)) / n, 3),
                n11_0=round(sum(x[0] == 0 for x in rows) / n, 3), both_disc=round(sum(x[1] > 0 and x[2] > 0 for x in rows) / n, 3),
                read11=round(sum(x[0] for x in rows) / tr, 3), read10_01=round(sum(x[1] + x[2] for x in rows) / tr, 3), read00=round(sum(x[3] for x in rows) / tr, 3))
by = co.defaultdict(list)
for p in P:
    k = '/'.join(sorted((lab.get(p['mutation_i'], '?'), lab.get(p['mutation_j'], '?'))))
    by[k].append([int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')])
print('| real layers | pairs | reads | pure11 | n11=0 | both 10&01 | read 11 | read 10+01 | read 00 |'); print('|---' * 9 + '|')
for k, v in sorted(by.items(), key=lambda kv: -len(kv[1]))[:6]:
    m = mix(v); print(f'| {k} | ' + ' | '.join(str(m[x]) for x in ('pairs', 'reads', 'pure11', 'n11_0', 'both_disc', 'read11', 'read10_01', 'read00')) + ' |')
# sim by truth relation
sb = co.defaultdict(list)
for d in sorted(glob.glob(f'{SIM}/s3*/in')):
    T = {r['mutation_id']: r['clone'] for r in rd(f'{d}/truth.tsv')}; C = {r['mutation_id']: float(r['true_ccf']) for r in rd(f'{d}/truth.tsv')}
    for p in rd(f'{d}/pairs.tsv'):
        n = [int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')]
        if not sum(n): continue
        i, j = p['mutation_i'], p['mutation_j']
        k = 'truncal/truncal' if C[i] >= .999 and C[j] >= .999 else 'same clone (sub)' if T[i] == T[j] else 'truncal/sub' if max(C[i], C[j]) >= .999 else 'diff sub clones'
        sb[k].append(n)
for k, v in sorted(sb.items(), key=lambda kv: -len(kv[1])):
    m = mix(v); print(f'| sim {k} | ' + ' | '.join(str(m[x]) for x in ('pairs', 'reads', 'pure11', 'n11_0', 'both_disc', 'read11', 'read10_01', 'read00')) + ' |')
# close truncal pairs
close = [(p['mutation_i'], p['mutation_j']) for p in P if lab.get(p['mutation_i']) == 'truncal' == lab.get(p['mutation_j'])
         and pos(p['mutation_i'])[0] == pos(p['mutation_j'])[0] and abs(pos(p['mutation_i'])[1] - pos(p['mutation_j'])[1]) <= 50]
snv = {m for pr in close for m in pr}
reg = co.Counter((pos(m)[0], pos(m)[1] // 10000) for m in snv)
print(f'\nclose (<=50 bp) truncal pairs {len(close)}, SNVs {len(snv)}, 10-kb bins {len(reg)}; biggest bins {reg.most_common(5)}')
labs = {m for m in lab if lab[m] not in ('none',) and D.get(m) and own(D[m])}
adj = [(a, b) for p in P for a, b in [(p['mutation_i'], p['mutation_j'])] if a in labs and b in labs and pos(a)[0] == pos(b)[0] and abs(pos(a)[1] - pos(b)[1]) <= 10]
print(f'labelled pairs <=10 bp apart: {len(adj)}; distinct SNVs {len({m for x in adj for m in x})}')
# all labelled SNVs: nearest-neighbour distance distribution
by_c = co.defaultdict(list)
for m in labs: c, p = pos(m); by_c[c].append(p)
nn = []
for c, v in by_c.items():
    v.sort()
    for k, p in enumerate(v):
        d = min([abs(p - v[k - 1])] if k else [10**9] + []) if True else 0
        d = min(d, abs(v[k + 1] - p) if k + 1 < len(v) else 10**9); nn.append(d)
nn.sort(); N = len(nn)
print('labelled SNVs nearest-neighbour distance: frac <=10 bp %.3f, <=1 kb %.3f, <=10 kb %.3f, <=36 kb %.3f (N=%d)' % tuple([sum(x <= t for x in nn) / N for t in (10, 1000, 10000, 36000)] + [N]))
# pairs with n_tot > own depth
O = {m: own(r) for m, r in D.items() if own(r)}
bad = [p for p in P if p['mutation_i'] in O and p['mutation_j'] in O and sum(int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')) > min(sum(O[p['mutation_i']]), sum(O[p['mutation_j']]))]
print(f'\npairs n_tot > min own-HP depth: {len(bad)}; by layer', co.Counter('/'.join(sorted((lab.get(p["mutation_i"]), lab.get(p["mutation_j"])))) for p in bad).most_common(4))
# HP NA
na = sum(r['snv_hp'] not in ('HP1', 'HP2') for r in D.values())
print(f'real ONT SNVs with snv_hp NA: {na}/{len(D)}; truncal {sum(r["snv_hp"] not in ("HP1","HP2") and lab.get(m)=="truncal" for m, r in D.items())}')
sna = st = 0
for d in sorted(glob.glob(f'{SIM}/s3*/in')):
    for r in rd(f'{d}/data_hp.tsv'): st += 1; sna += r['snv_hp'] not in ('HP1', 'HP2')
print(f'sim SNVs with snv_hp NA: {sna}/{st}')
