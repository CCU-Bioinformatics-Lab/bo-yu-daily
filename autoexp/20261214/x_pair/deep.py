"""x_pair deep-dive: stratify real HG008 ONT pairs by single-cell layer and SNV density; VAF tail of truncal SNVs;
where the per-read errors in truncal x truncal pairs sit (concentration across pairs, distance, own-HP ref count).
usage: python3 deep.py [real_data_hp real_pairs labels]   (defaults = HG008 ONT c4 + input/labels.tsv)"""
import csv, sys, glob, statistics as st, collections as co
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261214/x_pair')
B = '/bip8_disk/boyu114/hg008_haploclone'
dhp, pairs, labels = (sys.argv[1:4] if len(sys.argv) > 3 else (f'{B}/c4/data_hp.tsv', f'{B}/c4/pairs.tsv', f'{B}/input/labels.tsv'))
SIM = '/bip8_disk/boyu114/autoexp_20261214_data/tune/ontbad'


def rd(p): return list(csv.DictReader(open(p), delimiter='\t'))


def own(r):
    h = r['snv_hp']
    if h not in ('HP1', 'HP2'): return None
    o = 'hp1' if h == 'HP1' else 'hp2'; x = 'hp2' if h == 'HP1' else 'hp1'
    return int(r['ref_' + o]), int(r['alt_' + o]), int(r['ref_' + x]), int(r['alt_' + x])


def pos(m): c, p = m.rsplit('_', 3)[:2]; return c, int(p)


D = {r['mutation_id']: r for r in rd(dhp)}; O = {m: own(r) for m, r in D.items() if own(r)}
lab = {r['mutation_id']: r['layer'] for r in rd(labels)}
P = rd(pairs)
# local density: # SNVs (all 5816) within +-50 kb
bychr = co.defaultdict(list)
for m in D: c, p = pos(m); bychr[c].append(p)
for c in bychr: bychr[c].sort()
import bisect
def dens(m):
    c, p = pos(m); v = bychr[c]; return bisect.bisect_right(v, p + 50000) - bisect.bisect_left(v, p - 50000) - 1

print('## 1. real ONT pairs by layer combo (pairs with >=1 read)')
cnt = co.Counter(); reads = co.Counter(); snvs = co.defaultdict(set)
for p in P:
    a, b = sorted((lab.get(p['mutation_i'], '?'), lab.get(p['mutation_j'], '?'))); k = f'{a}x{b}'
    cnt[k] += 1; reads[k] += sum(int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')); snvs[k] |= {p['mutation_i'], p['mutation_j']}
print('| layers | pairs | SNVs | reads |'); print('|---|---|---|---|')
for k, v in cnt.most_common(12): print(f'| {k} | {v} | {len(snvs[k])} | {reads[k]} |')
layc = co.Counter(lab.get(m) for m in O)
print('\nSNVs with HP by layer:', dict(layc))
dd = co.Counter()
for m in O: d = dens(m); dd['0' if d == 0 else '1-2' if d <= 2 else '3-9' if d <= 9 else '10+'] += 1
print('SNVs by # other SNVs within +-50 kb:', dict(dd))
dl = co.Counter((lab.get(m), dens(m) >= 10) for m in O)
print('SNVs with >=10 neighbours in 100 kb, by layer:', {k[0]: v for k, v in dl.items() if k[1]})

# pairs per SNV for labelled (non-'none') SNVs only, and excluding dense
lab_snv = {m for m in O if lab.get(m) not in (None, 'none')}
lp = [p for p in P if p['mutation_i'] in lab_snv and p['mutation_j'] in lab_snv]
inp = {p['mutation_i'] for p in lp} | {p['mutation_j'] for p in lp}
print(f'\nlabelled-only: SNVs {len(lab_snv)}, pairs {len(lp)}, pairs/SNV {len(lp)/len(lab_snv):.3f}, SNVs in a pair {len(inp)} ({len(inp)/len(lab_snv):.3f})')
sp = [p for p in P if dens(p['mutation_i']) < 10 and dens(p['mutation_j']) < 10]
sps = {m for m in O if dens(m) < 10}; inp2 = {p['mutation_i'] for p in sp} | {p['mutation_j'] for p in sp}
print(f'sparse-only (<10 SNVs in +-50 kb): SNVs {len(sps)}, pairs {len(sp)}, pairs/SNV {len(sp)/len(sps):.3f}, in a pair {len(inp2)/len(sps):.3f}')
nt = sorted(sum(int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')) for p in lp)
print('labelled pairs n_tot q10/25/50/75/90:', [nt[int(f * len(nt))] for f in (.1, .25, .5, .75, .9)])
dist = sorted(abs(pos(p['mutation_i'])[1] - pos(p['mutation_j'])[1]) for p in lp)
print('labelled pairs distance q10/25/50/75/90:', [dist[int(f * len(dist))] for f in (.1, .25, .5, .75, .9)])
mx = max(dist); print('labelled max distance', mx)

print('\n## 2. truncal own-HP ref fraction tail (truth labels / sim truth)')
def tail(vals):
    n = len(vals); return [n] + [f'{sum(v >= t for v in vals)/n:.4f}' for t in (0.1, 0.2, 0.3, 0.5)]
real_rf = [(o[0] / (o[0] + o[1]), o[0] + o[1]) for m, o in O.items() if lab.get(m) == 'truncal' and o[0] + o[1] > 0]
sim_rf = []; sim_dep = []
for d in sorted(glob.glob(f'{SIM}/s3*/in')):
    T = {r['mutation_id']: float(r['true_ccf']) for r in rd(f'{d}/truth.tsv')}
    for r in rd(f'{d}/data_hp.tsv'):
        o = own(r)
        if o and T[r['mutation_id']] >= 0.999 and o[0] + o[1] > 0: sim_rf.append((o[0] / (o[0] + o[1]), o[0] + o[1]))
print('| set | n | ref>=10% | >=20% | >=30% | >=50% |'); print('|---|---|---|---|---|---|')
print('| real ONT truncal |', ' | '.join(map(str, tail([x for x, _ in real_rf]))), '|')
print('| sim truncal |', ' | '.join(map(str, tail([x for x, _ in sim_rf]))), '|')
# same restricted to depth >= 15
print('| real ONT truncal dep>=15 |', ' | '.join(map(str, tail([x for x, n in real_rf if n >= 15]))), '|')
print('| sim truncal dep>=15 |', ' | '.join(map(str, tail([x for x, n in sim_rf if n >= 15]))), '|')
# dispersion without SNVs ref>=30%
def disp(v):
    A = sum((1 - x) * n for x, n in v); N = sum(n for _, n in v); p = A / N
    return sum(((1 - x) * n - n * p) ** 2 / (n * p * (1 - p)) for x, n in v) / (len(v) - 1), 1 - p
print('dispersion (ref rate) real all', disp(real_rf), ' real ref<30%', disp([z for z in real_rf if z[0] < 0.3]))
print('dispersion (ref rate) sim  all', disp(sim_rf), ' sim ref<30%', disp([z for z in sim_rf if z[0] < 0.3]))
# real truncal ref rate by density / by wrong-HP alt / by unphased
print('\nreal truncal ref rate by local density:')
for lo, hi in ((0, 0), (1, 2), (3, 9), (10, 10**6)):
    v = [(O[m][0], O[m][0] + O[m][1]) for m in O if lab.get(m) == 'truncal' and lo <= dens(m) <= hi]
    if v: print(f'  dens {lo}-{hi}: n={len(v)} ref rate={sum(a for a,_ in v)/sum(n for _,n in v):.4f} disp={disp([(a/n,n) for a,n in v if n])[0]:.2f}')
print('real truncal ref rate by chromosome (n>=100):')
byc = co.defaultdict(list)
for m in O:
    if lab.get(m) == 'truncal': byc[pos(m)[0]].append((O[m][0], O[m][0] + O[m][1]))
for c, v in sorted(byc.items(), key=lambda kv: -len(kv[1])):
    if len(v) >= 100: print(f'  {c}: n={len(v)} ref rate={sum(a for a,_ in v)/sum(n for _,n in v):.4f}')
# substitution type
print('real truncal ref rate by substitution:')
bys = co.defaultdict(list)
for m in O:
    if lab.get(m) == 'truncal':
        r, a = m.rsplit('_', 2)[1:]; bys[f'{r}>{a}'].append((O[m][0], O[m][0] + O[m][1]))
for k, v in sorted(bys.items(), key=lambda kv: -len(kv[1])):
    print(f'  {k}: n={len(v)} ref rate={sum(a for a,_ in v)/sum(n for _,n in v):.4f}')

print('\n## 3. truncal x truncal pairs: error reads')
def tt_stats(Pairs, T, Om, getd=None):
    rows = []
    for p in Pairs:
        i, j = p['mutation_i'], p['mutation_j']
        if i in T and j in T:
            n = [int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')]
            if sum(n): rows.append((n, i, j, getd(i, j) if getd else None))
    R = sum(sum(n) for n, *_ in rows); e = [sum(n) - n[0] for n, *_ in rows]
    es = sorted(e, reverse=True); top = sum(es[:max(1, len(es) // 10)])
    n00 = sorted((n[3] for n, *_ in rows), reverse=True)
    return dict(pairs=len(rows), reads=R, err=sum(e), err_rate=sum(e) / R, top10pct_pairs_share_of_err=top / max(1, sum(e)),
                n00=sum(n00), pairs_with_00=sum(x > 0 for x in n00), pairs_00_ge2=sum(x >= 2 for x in n00),
                share00_top10=sum(n00[:max(1, len(n00) // 10)]) / max(1, sum(n00))), rows
Treal = {m for m in O if lab.get(m) == 'truncal'}
sr, rows = tt_stats(P, Treal, O, lambda i, j: abs(pos(i)[1] - pos(j)[1]))
print('real ONT', sr)
agg = co.Counter(); simrows = []
for d in sorted(glob.glob(f'{SIM}/s3*/in')):
    T = {r['mutation_id'] for r in rd(f'{d}/truth.tsv') if float(r['true_ccf']) >= 0.999}
    s, rr = tt_stats(rd(f'{d}/pairs.tsv'), T, None); simrows += rr
    for k in ('pairs', 'reads', 'err', 'n00', 'pairs_with_00', 'pairs_00_ge2'): agg[k] += s[k]
print('sim (120 pooled)', dict(agg), 'err_rate', agg['err'] / agg['reads'])
def conc(rows):
    e = sorted((sum(n) - n[0] for n, *_ in rows), reverse=True); tot = sum(e)
    return {f'top{f}%': round(sum(e[:max(1, int(len(e) * f / 100))]) / tot, 3) for f in (5, 10, 25)}, f'pairs with 0 err {sum(x == 0 for x in e)/len(e):.3f}'
print('error concentration real', conc(rows), ' sim', conc(simrows))
# per-pair error rate vs binomial: dispersion of err count across pairs
def edisp(rows):
    R = sum(sum(n) for n, *_ in rows); E = sum(sum(n) - n[0] for n, *_ in rows); p = E / R
    return sum(((sum(n) - n[0]) - sum(n) * p) ** 2 / (sum(n) * p * (1 - p)) for n, *_ in rows) / (len(rows) - 1)
print(f'per-pair error count dispersion (1 = binomial): real {edisp(rows):.2f}  sim {edisp(simrows):.2f}')
print('real truncal pair error rate by distance:')
for lo, hi in ((0, 50), (51, 1000), (1001, 5000), (5001, 20000), (20001, 10**7)):
    v = [n for n, i, j, d in rows if lo <= d <= hi]
    if v: R = sum(map(sum, v)); print(f'  {lo}-{hi} bp: pairs {len(v)} reads {R} err {(R - sum(n[0] for n in v))/R:.4f} 00 {sum(n[3] for n in v)/R:.4f}')
# dense vs sparse
for lab_, cond in (('sparse', lambda i, j: dens(i) < 10 and dens(j) < 10), ('dense', lambda i, j: not (dens(i) < 10 and dens(j) < 10))):
    v = [n for n, i, j, d in rows if cond(i, j)]
    if v: R = sum(map(sum, v)); print(f'  {lab_}: pairs {len(v)} reads {R} err {(R - sum(n[0] for n in v))/R:.4f} 10 {sum(n[1] for n in v)/R:.4f} 01 {sum(n[2] for n in v)/R:.4f} 00 {sum(n[3] for n in v)/R:.4f}')
# per-SNV: how many ref reads at own site vs discordant reads in its pairs
print('\n## 4. per-SNV consistency (truncal, real): own-HP ref rate vs its pair "ref-at-this-site" rate')
site_ref = co.Counter(); site_tot = co.Counter()
for n, i, j, d in rows:
    t = sum(n); site_ref[i] += n[2] + n[3]; site_tot[i] += t; site_ref[j] += n[1] + n[3]; site_tot[j] += t
both = [m for m in site_tot if site_tot[m] >= 10]
a = sum(O[m][0] for m in both) / sum(O[m][0] + O[m][1] for m in both); b = sum(site_ref[m] for m in both) / sum(site_tot[m] for m in both)
print(f'real: SNVs {len(both)}: own-HP ref rate {a:.4f}; ref-at-site rate in spanning reads (counted once per pair) {b:.4f}')
ssr = co.Counter(); sst = co.Counter(); ownr = {}; idx = 0
for d in sorted(glob.glob(f'{SIM}/s3*/in')):
    T = {r['mutation_id'] for r in rd(f'{d}/truth.tsv') if float(r['true_ccf']) >= 0.999}
    Od = {r['mutation_id']: own(r) for r in rd(f'{d}/data_hp.tsv')}
    for p in rd(f'{d}/pairs.tsv'):
        i, j = p['mutation_i'], p['mutation_j']
        if i in T and j in T:
            n = [int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')]; t = sum(n)
            ssr[(d, i)] += n[2] + n[3]; sst[(d, i)] += t; ssr[(d, j)] += n[1] + n[3]; sst[(d, j)] += t
            ownr[(d, i)] = Od[i]; ownr[(d, j)] = Od[j]
both = [k for k in sst if sst[k] >= 10]
a = sum(ownr[k][0] for k in both) / sum(ownr[k][0] + ownr[k][1] for k in both); b = sum(ssr[k] for k in both) / sum(sst[k] for k in both)
print(f'sim : SNVs {len(both)}: own-HP ref rate {a:.4f}; ref-at-site rate in spanning reads {b:.4f}')
# real pairs n_tot vs min own-HP depth
over = [(sum(int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')), min(O[p['mutation_i']][0] + O[p['mutation_i']][1], O[p['mutation_j']][0] + O[p['mutation_j']][1]))
        for p in P if p['mutation_i'] in O and p['mutation_j'] in O]
print(f'real pairs n_tot > min own-HP depth: {sum(t > m for t, m in over)}/{len(over)}; n_tot > 1.2*min: {sum(t > 1.2 * m for t, m in over)}')
