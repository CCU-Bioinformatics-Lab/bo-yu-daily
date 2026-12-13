"""R4: copy of real/prep.py for HG008 PacBio (input path + sample only). Build SC4/haploclone workdirs for HG008 ONT (1+1) from the 11-13 input + HP-restricted pairs (recount_pairs.py).
SNVs with snv_hp NA (no HP-tagged alt read) are dropped (sc4 load needs an HP). Pairs: only same-HP, both SNVs kept;
sc4 enumerates pair-graph components exactly, so pairs are added greedily by spanning-read count (desc) and a pair is
skipped if it would make a component > CAP SNVs (sim components were <= 5). Variant 'lab' keeps only SNVs with a
reference layer != none (upper bound without false positives; uses labels as a filter only).
usage: python3 prep.py PAIRS_HP.tsv OUTROOT"""
import sys, csv, os, collections as co
I = '/bip8_disk/boyu114/hg008_haploclone_pacbio/input/'; CAP = 5
pairs_in, root = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(I + 'data_hp.tsv'), delimiter='\t'))
lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(I + 'labels.tsv'), delimiter='\t')}
P = list(csv.DictReader(open(pairs_in), delimiter='\t'))
for name, keep in (('all', lambda m: True), ('lab', lambda m: lab[m] != 'none')):
    W = f'{root}/{name}/in'; os.makedirs(W, exist_ok=True)
    rr = [r for r in rows if r['snv_hp'] in ('HP1', 'HP2') and keep(r['mutation_id'])]
    ids = {r['mutation_id'] for r in rr}
    with open(f'{W}/data_hp.tsv', 'w') as f:
        cols = list(rows[0].keys()) + ['segment_id']; f.write('\t'.join(cols) + '\n')
        for r in rr: f.write('\t'.join([r[c] for c in cols[:-1]] + ['s1']) + '\n')
    open(f'{W}/segments.tsv', 'w').write('segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\ns1\tHG008_p23_PacBio\t1\t1\t1\t1\t0\n')
    cand = [p for p in P if p['mutation_i'] in ids and p['mutation_j'] in ids]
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
    with open(f'{W}/pairs.tsv', 'w') as fo:
        fo.write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n')
        for p in kept: fo.write('\t'.join(p[k] for k in ('mutation_i', 'mutation_j', 'hap', 'n11', 'n10', 'n01', 'n00')) + '\n')
    lc = co.Counter(tuple(sorted((lab[p['mutation_i']], lab[p['mutation_j']]))) for p in kept)
    inpair = {p['mutation_i'] for p in kept} | {p['mutation_j'] for p in kept}
    tot = [sum(int(p[k]) for p in kept) for k in ('n11', 'n10', 'n01', 'n00')]
    print(f'[{name}] SNVs {len(rr)} (layers {dict(co.Counter(lab[m] for m in ids))}); same-HP pairs avail {len(cand)}, kept {len(kept)}; '
          f'SNVs in a kept pair {len(inpair)} (labelled {sum(lab[m] != "none" for m in inpair)}); reads 11/10/01/00 {tot}; '
          f'kept by layer {lc.most_common(8)}')
