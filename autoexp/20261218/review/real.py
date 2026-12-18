"""Review experiment 1: REAL HG008 ONT reads, truncal SNVs in true 1+1 regions (filter of badsite/true11.py), own-haplotype reads thinned to ~20x, real errors and real read pairs kept.
Clones are planted: each read draws ONE cell; for an SNV given to a subclone, reads from cells without it get R. K=1 as is; K=2: CCF .4 (half of SNVs); K=3: .7 and .3 nested (quarter each).
4 disjoint genome blocks x 5 thinnings = 20 sets per K (NOT 20 independent samples). usage: python3 real.py <set name> <clean|raw>"""
import sys, collections, os, itertools, numpy as np
S, mode = sys.argv[1:3]; D = '/bip8_disk/boyu114/autoexp_20261218_data/'; tab = 'autoexp/20261215/eda/snv_table.tsv'; T = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f))
    if r['cls'] == 'truncal' and r['tcn'] == '2' and r['bench_hap'] in ('1', '2'): T[f[0], f[1]] = r['bench_hap']
c = collections.defaultdict(collections.Counter); RD = []
for l in open(D + 'hg008_reads/ONT.reads.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[5] == '0': continue
    o = []
    for x in f[9].split(','):
        p, s = x.split(':'); k = (f[1], p)
        if k in T: own = f[5] == T[k]; c[k]['own' if own else 'oth'] += 1; own and s in 'RA' and o.append((k, s))
    if o and not (mode == 'clean' and min(int(f[6]), int(f[7])) > 0): RD.append(o)
by = collections.defaultdict(list)
for k, q in c.items():
    if q['own']: by[k[0]].append((int(k[1]), q['oth'] / (q['own'] + q['oth']), k))
ok = []
for ch, v in by.items():
    v.sort(); P = np.array([x[0] for x in v]); Q = np.array([x[1] for x in v])
    for p, _, k in v:
        if .35 <= np.median(Q[abs(P - p) < 2e6]) <= .65: ok.append(k)
dep = collections.Counter(k for o in RD for k, _ in o); ok = [k for k in ok if dep[k] >= 10]
order = sorted(ok, key=lambda k: (int(k[0][3:].replace('X', '23').replace('Y', '24')), int(k[1]))); blocks = np.array_split(order, 4) if False else [order[i * len(order) // 4:(i + 1) * len(order) // 4] for i in range(4)]
print('sites', len(ok), 'block sizes', [len(b) for b in blocks], 'mean own depth', np.mean([dep[k] for k in ok]))
for K, b, t in itertools.product((1, 2, 3), range(4), range(5)):
    rng = np.random.default_rng([K, b, t, 20261219]); B = set(blocks[b]); frac = min(.8, 20 / np.mean([dep[k] for k in B])); n = K * 1000 + b * 10 + t; W = f'{D}sets/{S}/s{n}'; os.makedirs(W + '/in', exist_ok=True); os.makedirs(W + '/work', exist_ok=True)
    cc = {1: [1.], 2: [1., .4], 3: [1., .7, .3]}[K]; pr = {1: [1.], 2: [.5, .5], 3: [.5, .25, .25]}[K]; cl = {k: int(rng.choice(K, p=pr)) for k in blocks[b]}
    cnt = collections.defaultdict(lambda: [0, 0]); pair = collections.defaultdict(lambda: [0] * 4)
    for o in RD:
        o = [(k, s) for k, s in o if k in B]
        if not o or rng.random() > frac: continue
        u = rng.random(); o = [(k, s if u < cc[cl[k]] else 'R') for k, s in o]
        for k, s in o: cnt[k][s == 'R'] += 1
        for (k1, s1), (k2, s2) in itertools.combinations(o, 2):
            if T[k1] == T[k2]: pair[k1, k2][(s1 == 'R') * 2 + (s2 == 'R')] += 1
    ids = {k: f'm{i}' for i, k in enumerate(k for k in blocks[b] if cnt[k][0] > 0)}
    hd = 'mutation_id sample_id ref_counts alt_counts major_cn minor_cn normal_cn tumour_content snv_hp cn_hp1 cn_hp2 ref_hp1 alt_hp1 ref_hp2 alt_hp2 ref_unphased alt_unphased segment_id'.split()
    L = []
    for k, i in ids.items():
        a, r = cnt[k]; h = T[k]; L.append([i, 'S1', r, a, 1, 1, 2, 1.0, 'HP' + h, 1, 1] + ([r, a, 0, 0] if h == '1' else [0, 0, r, a]) + [0, 0, 's1'])
    txt = '\n'.join('\t'.join(map(str, x)) for x in [hd] + L) + '\n'; open(W + '/in/data_hp.tsv', 'w').write(txt); open(W + '/work/a1.tsv', 'w').write(txt)
    # pattern order: alt-alt, alt-ref, ref-alt, ref-ref = n11 n10 n01 n00
    open(W + '/in/pairs.tsv', 'w').write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n' + ''.join('\t'.join(map(str, [ids[a], ids[b_], 'HP' + T[a]] + q)) + '\n' for (a, b_), q in pair.items() if a in ids and b_ in ids))
    open(W + '/in/truth.tsv', 'w').write('mutation_id\tclone\tallele\ttrue_ccf\n' + ''.join(f'{i}\tc{cl[k]}\tA\t{cc[cl[k]]}\n' for k, i in ids.items()))
    open(W + '/in/truth_tree.tsv', 'w').write('clone\tparent\ttrue_ccf\n' + ''.join(f'c{j}\t{"root" if j == 0 else "c" + str(j - 1)}\t{x}\n' for j, x in enumerate(cc)))
