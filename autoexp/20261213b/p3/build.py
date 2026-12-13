"""P3: build masked (BQ>=20) ONT lab-set inputs from pileup obs + measure the RULE.md quantities.
usage: python3 build.py OBS.tsv.gz OUTROOT   (writes OUTROOT/{lab_bq20,lab_unmasked_check}/in, prints measures)"""
import sys, csv, gzip, os, collections as co
import numpy as np
R = '/bip8_disk/boyu114/autoexp_20261213b_data/real/'
I = '/bip8_disk/boyu114/hg008_haploclone/input/'
CAP, BQMIN = 5, 20
obs_p, root = sys.argv[1], sys.argv[2]
orig = {r['mutation_id']: r for r in csv.DictReader(open(R + 'lab/in/data_hp.tsv'), delimiter='\t')}
lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(I + 'labels.tsv'), delimiter='\t')}
obs = co.defaultdict(list)
for r in csv.DictReader(gzip.open(obs_p, 'rt'), delimiter='\t'):
    obs[r['mutation_id']].append((r['read'], r['base'], r['hp'], int(r['bq'])))

def counts(m, mask):
    n = co.Counter()
    for _, b, h, q in obs[m]:
        if mask and q < BQMIN: continue
        n[('alt_' if b == 'A' else 'ref_') + {'1': 'hp1', '2': 'hp2', 'U': 'unphased'}[h]] += 1
    return n

K = ['ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_unphased', 'alt_unphased']
# 1) unmasked reproduces data_hp.tsv
bad = sum(any(counts(m, False)[k] != int(orig[m][k]) for k in K) for m in orig)
print(f'unmasked check: {bad} / {len(orig)} SNVs differ from real/lab/in/data_hp.tsv')
# 2) masked table
rows, hp_new = [], {}
dep0 = dep1 = 0; flip = co.Counter(); na = co.Counter()
for m, o in orig.items():
    n0, n1 = counts(m, False), counts(m, True)
    dep0 += sum(n0.values()); dep1 += sum(n1.values())
    s = 'HP1' if n1['alt_hp1'] > n1['alt_hp2'] else 'HP2' if n1['alt_hp2'] > n1['alt_hp1'] else 'NA'
    if s == 'NA': na[lab[m]] += 1; continue
    if s != o['snv_hp']: flip[lab[m]] += 1
    hp_new[m] = s
    ref = n1['ref_hp1'] + n1['ref_hp2'] + n1['ref_unphased']; alt = n1['alt_hp1'] + n1['alt_hp2'] + n1['alt_unphased']
    rows.append({**o, 'ref_counts': ref, 'alt_counts': alt, 'snv_hp': s, **{k: n1[k] for k in K}})
print(f'depth retained {dep1}/{dep0} = {dep1/dep0:.4f} (removed {1-dep1/dep0:.2%})')
print(f'masked snv_hp NA (dropped): {dict(na)}; flipped HP: {dict(flip)}; kept {len(rows)} {dict(co.Counter(lab[r["mutation_id"]] for r in rows))}')

# 3) pairs (recount_pairs rule) with/without mask
def pair_counts(mi, mj, H, mask):
    o = 'HP2' if H == 'HP1' else 'HP1'
    x = {r: (b, 'HP' + h if h != 'U' else 'U') for r, b, h, q in obs[mi] if not (mask and q < BQMIN)}
    y = {r: (b, 'HP' + h if h != 'U' else 'U') for r, b, h, q in obs[mj] if not (mask and q < BQMIN)}
    c = co.Counter()
    for n in x.keys() & y.keys():
        hs = {x[n][1], y[n][1]}
        if H in hs and o not in hs: c[x[n][0] + y[n][0]] += 1
    return c
P = [p for p in csv.DictReader(open(R + 'pairs_hp_all.tsv'), delimiter='\t') if p['mutation_i'] in orig and p['mutation_j'] in orig]
pb = 0; cand = []
for p in P:
    c0 = pair_counts(p['mutation_i'], p['mutation_j'], p['hap'], False)
    pb += [c0['AA'], c0['AR'], c0['RA'], c0['RR']] != [int(p[k]) for k in ('n11', 'n10', 'n01', 'n00')]
    if hp_new.get(p['mutation_i']) == p['hap'] == hp_new.get(p['mutation_j']):
        c1 = pair_counts(p['mutation_i'], p['mutation_j'], p['hap'], True)
        if sum(c1.values()): cand.append({**p, 'n11': c1['AA'], 'n10': c1['AR'], 'n01': c1['RA'], 'n00': c1['RR']})
print(f'pairs: lab candidates {len(P)}, unmasked recount differs {pb}; masked with reads {len(cand)}')
cand.sort(key=lambda p: -sum(int(p[k]) for k in ('n11', 'n10', 'n01', 'n00')))
par, size = {}, {}
def f(x):
    if x not in par: par[x], size[x] = x, 1
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
kept = []
for p in cand:
    a, b = f(p['mutation_i']), f(p['mutation_j'])
    if a != b:
        if size[a] + size[b] > CAP: continue
        par[a] = b; size[b] += size[a]
    kept.append(p)
W = f'{root}/lab_bq20/in'; os.makedirs(W, exist_ok=True)
cols = list(next(iter(orig.values())).keys())
with open(f'{W}/data_hp.tsv', 'w') as fo:
    fo.write('\t'.join(cols) + '\n')
    for r in rows: fo.write('\t'.join(str(r[c]) for c in cols) + '\n')
open(f'{W}/segments.tsv', 'w').write(open(R + 'lab/in/segments.tsv').read())
with open(f'{W}/pairs.tsv', 'w') as fo:
    fo.write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n')
    for p in kept: fo.write('\t'.join(str(p[k]) for k in ('mutation_i', 'mutation_j', 'hap', 'n11', 'n10', 'n01', 'n00')) + '\n')
lc = co.Counter(tuple(sorted((lab[p['mutation_i']], lab[p['mutation_j']]))) for p in kept)
tot = [sum(int(p[k]) for p in kept) for k in ('n11', 'n10', 'n01', 'n00')]
print(f'pairs kept (cap {CAP}) {len(kept)}; reads 11/10/01/00 {tot}; by layer {lc.most_common(6)}')

# 4) own-HP VAF measures
rng = np.random.default_rng(1)
def own(table, hpmap, mask):
    out = co.defaultdict(list)
    for m in table:
        h = hpmap.get(m, 'NA')
        if h == 'NA': continue
        n = counts(m, mask); a, r = n['alt_hp' + h[-1]], n['ref_hp' + h[-1]]
        out[lab[m]].append((a, r))
    return {k: np.array(v, float) for k, v in out.items()}
def gap(d):
    t, l = d['truncal'], d['L111']
    v = lambda x: x[:, 0].sum() / x[:, :2].sum()
    g = v(t) - v(l)
    bs = [v(t[rng.integers(0, len(t), len(t))]) - v(l[rng.integers(0, len(l), len(l))]) for _ in range(2000)]
    se_b = float(np.std(bs)); se_bin = np.sqrt(v(t) * (1 - v(t)) / t.sum() + v(l) * (1 - v(l)) / l.sum())
    return v(t), v(l), g, se_b, se_bin, len(t), len(l), t.sum(), l.sum()
orig_hp = {m: o['snv_hp'] for m, o in orig.items()}
for name, hpmap, mask in (('unmasked, orig snv_hp', orig_hp, False), ('masked, orig snv_hp', orig_hp, True),
                          ('masked, masked snv_hp [verdict]', hp_new, True)):
    d = own(orig, hpmap, mask)
    vt, vl, g, sb, sn, nt, nl, dt, dl = gap(d)
    t = d['truncal']; frac1 = (t[:, 1] >= 1).mean()
    oth = {k: f'{v[:,0].sum()/v.sum():.4f}(n{len(v)})' for k, v in d.items() if k not in ('truncal', 'L111')}
    print(f'[{name}] truncal own-HP VAF {vt:.4f} (ref frac {1-vt:.4f}; SNVs with >=1 ref {frac1:.1%}; n {nt}, reads {dt:.0f}); '
          f'L111 {vl:.4f} (n {nl}, reads {dl:.0f}); gap {g:.4f}, SE boot {sb:.4f} binom {sn:.4f}, gap/SE {g/sb:.2f}; others {oth}')
