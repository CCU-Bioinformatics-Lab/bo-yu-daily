"""A3: leak shape. Per line: B1' (balanced hVAF > 0.8 KS, 3 seeds) and site clustering of carrying-HP ref reads
(observed n sites with ref >= 2 / expected under one per-read rate, binomial at each site's depth; trunk-like balanced
sites hVAF > 0.8, carrying depth >= 8), real vs sim. usage: leak_shape.py cfg [cfg...]"""
import sys, math, statistics as st
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval'); import stats
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'; Q = '/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/'
O = '/bip8_disk/boyu114/autoexp_20261210b_data/simbulk'
T = {'HG008': Q + 'HG008.snv.tsv.gz', 'HCC1395': P + 'HCC1395.snv.tsv.gz', 'H2009': P + 'H2009.snv.tsv.gz',
     'HCC1937': P + 'HCC1937.snv.tsv.gz', 'H1437': P + 'H1437.snv.tsv.gz', 'COLO829': Q + 'COLO829.snv.tsv.gz'}
def clump(rows):
    sites = []
    for h, d, r in stats.hvaf_rows([x for x in rows if x['balanced']]):
        if h > 0.8: sites.append((d, round((1 - h) * d)))
    p = sum(r for d, r in sites) / sum(d for d, r in sites)
    exp = sum(1 - (1 - p) ** d - d * p * (1 - p) ** (d - 1) for d, r in sites)
    return sum(r >= 2 for d, r in sites) / exp, p
real = {l: stats.read_real(p) for l, p in T.items()}
R = {l: stats.summarize(real[l], 0.8)['trunk_hvaf'] for l in T}
print('line\treal_clump\treal_rate\t' + '\t'.join(f'{c}_B1\t{c}_clump' for c in sys.argv[1:]))
tot = {c: [] for c in sys.argv[1:]}
for l in T:
    rc, rp = clump(real[l]); out = [l, f'{rc:.2f}', f'{rp:.4f}']
    for c in sys.argv[1:]:
        sims = [stats.read_sim(f'{O}/{l}_{c}_s{s}/diplosim.tsv') for s in (1, 2, 3)]
        b = st.mean(stats.ks(R[l], stats.summarize(x, 0.8)['trunk_hvaf']) for x in sims)
        k = st.mean(clump(x)[0] for x in sims); tot[c].append(b)
        out += [f'{b:.3f}', f'{k:.2f}']
    print('\t'.join(out))
print('mean B1\'', {c: round(st.mean(v), 3) for c, v in tot.items()})
