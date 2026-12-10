#!/usr/bin/env python3
"""(B) prototype of `--noise-from` (autoexp 20261210b): learn per-site noise from a real line's table and put it on a
noise-free diplosim run, without a parametric model.
Donor pool = real balanced SNVs with hVAF > 0.8 (trunk-like) and carrying-HP depth >= MIN_D (to limit the donor's own
binomial noise). Per donor site: r_c = carrying-HP depth / median, r_o = other-HP depth / median,
e = ref share on the carrying HP, m = share of phased alt reads on the other HP.
Per simulated SNV (balanced, true hVAF = TRUE_CCF): draw a donor; d_c ~ Poisson(r_c * mu), d_o ~ Poisson(r_o * mu)
(mu = median carrying depth of the noise-free sim); alt_c ~ Bin(d_c, CCF * (1 - e)); then k ~ Bin(alt_c, m) alt reads
move to the other HP.  Scoring: B1' (balanced hVAF > 0.8 KS, autoexp/20261210 bulk_eval/stats.py) per target line,
3 seeds of the noise-free per-line sims in autoexp_20261210_data/simbulk2/<line>_base_s<1..3>.
usage: noise_from.py [MIN_D]"""
import sys, csv, random, statistics as st, math
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval')
import stats
MIN_D = int(sys.argv[1]) if len(sys.argv) > 1 else 20
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
import os
H = os.environ.get('HG008_TABLE', '/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv')  # B2: rebuilt table via env
S = '/bip8_disk/boyu114/autoexp_20261210_data/simbulk2'
LINES = ['HG008', 'HCC1395', 'H2009', 'HCC1937', 'H1437']

def donors(rows):
    out = []
    for r in rows:
        if not r['balanced']: continue
        a1, a2 = r['hp1_alt'], r['hp2_alt']
        if a1 + a2 < 3: continue
        c, o = ('1', '2') if a1 >= a2 else ('2', '1')
        dc = r['hp' + c + '_alt'] + r['hp' + c + '_ref']; do = r['hp' + o + '_alt'] + r['hp' + o + '_ref']
        if dc < MIN_D or r['hp' + c + '_alt'] / dc <= 0.8: continue
        out.append([dc, do, r['hp' + c + '_ref'] / dc, r['hp' + o + '_alt'] / (a1 + a2)])
    med = st.median(d[0] for d in out)
    return [(dc / med, do / med, e, m) for dc, do, e, m in out]

def pois(rng, lam):
    if lam > 30: return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    L = math.exp(-lam); k = 0; p = rng.random()
    while p > L: k += 1; p *= rng.random()
    return k

def binom(rng, n, p):
    return sum(rng.random() < p for _ in range(n))

def apply(sim_path, pool, seed):
    rng = random.Random(seed)
    raw = list(csv.DictReader(open(sim_path), delimiter='\t'))
    mu = st.median(int(r['HP1_REF']) + int(r['HP1_ALT']) if r['ALLELE'] == 'A' else int(r['HP2_REF']) + int(r['HP2_ALT']) for r in raw)
    rows = []
    for r in raw:
        rc, ro, e, m = pool[rng.randrange(len(pool))]
        dc, do = pois(rng, rc * mu), pois(rng, ro * mu)
        ac = binom(rng, dc, float(r['TRUE_CCF']) * (1 - e)); k = binom(rng, ac, m)
        c = {'alt': ac - k, 'ref': dc - ac}; o = {'alt': k, 'ref': do}
        A, B = (c, o) if r['ALLELE'] == 'A' else (o, c)
        rows.append({'hp1_ref': A['ref'], 'hp1_alt': A['alt'], 'hp2_ref': B['ref'], 'hp2_alt': B['alt'], 'unph': 0,
                     'balanced': r['CN_A'] in ('1', '1.0') and r['CN_B'] in ('1', '1.0')})
    return rows

if __name__ == '__main__':
    real = {l: stats.read_real(H if l == 'HG008' else P + l + '.snv.tsv.gz') for l in LINES}
    R = {l: stats.summarize(real[l], 0.8)['trunk_hvaf'] for l in LINES}
    pools = {l: donors(real[l]) for l in LINES}
    print('MIN_D', MIN_D, 'donors', {l: len(p) for l, p in pools.items()})
    srcs = {'HG008': lambda t: pools['HG008'], 'self': lambda t: pools[t],
            'others': lambda t: [d for l in LINES if l != t for d in pools[l]]}
    print('source\t' + '\t'.join(LINES) + '\theld(HCC1937,H1437)\tall_but_HG008')
    for name, f in srcs.items():
        v = {t: st.mean(stats.ks(R[t], stats.summarize(apply(f'{S}/{t}_base_s{s}/diplosim.tsv', f(t), 7 * s), 0.8)['trunk_hvaf']) for s in (1, 2, 3)) for t in LINES}
        print(name + '\t' + '\t'.join(f'{v[t]:.3f}' for t in LINES) + f"\t{(v['HCC1937'] + v['H1437']) / 2:.3f}\t{st.mean(v[t] for t in LINES[1:]):.3f}")
