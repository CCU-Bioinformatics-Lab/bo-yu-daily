"""N2: filtered copies of N1 inputs (n1/L36n/s<seed>/in, read-only) -> n2/<version>/s<seed>/in.
versions: oracle (drop all false SNVs = truth clone "0"); t78 / t60 (drop each false SNV w.p. 0.78 / 0.60, each true SNV w.p. 0.04;
RNG = random.Random(seed*1000 + version code)). Rows of data.tsv, data_hp.tsv, truth.tsv and pairs.tsv touching dropped SNVs are removed;
truth.tsv keeps only retained SNVs (so removed true SNVs are excluded from one-to-one); truth_full.tsv = original. usage: python3 make_inputs.py"""
import csv, random, os, shutil
D = '/bip8_disk/boyu114/autoexp_20261213b_data'; SRC = f'{D}/n1/L36n'
V = {'oracle': (1.0, 0.0, 0), 't78': (0.78, 0.04, 78), 't60': (0.60, 0.04, 60)}
def rw(src, dst, keep, cols):
    with open(src) as f, open(dst, 'w') as g:
        r = csv.reader(f, delimiter='\t'); w = csv.writer(g, delimiter='\t', lineterminator='\n'); h = next(r); w.writerow(h)
        ix = [h.index(c) for c in cols]
        for row in r:
            if all(row[i] in keep for i in ix): w.writerow(row)
os.makedirs(f'{D}/n2', exist_ok=True); log = open(f'{D}/n2/filter_counts.tsv', 'w'); log.write('version\tseed\tfalse_total\tfalse_kept\ttrue_total\ttrue_kept\n')
for v, (pf, pt, code) in V.items():
    for s in range(3001, 3121):
        I = f'{SRC}/s{s}/in'; O = f'{D}/n2/{v}/s{s}/in'; os.makedirs(O, exist_ok=True); os.makedirs(f'{D}/n2/{v}/s{s}/work', exist_ok=True)
        tc = [(r['mutation_id'], r['clone']) for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')]
        rng = random.Random(s * 1000 + code)
        keep = {m for m, c in tc if rng.random() >= (pf if c == '0' else pt)}
        for fn in ('data.tsv', 'data_hp.tsv', 'truth.tsv'): rw(f'{I}/{fn}', f'{O}/{fn}', keep, ['mutation_id'])
        rw(f'{I}/pairs.tsv', f'{O}/pairs.tsv', keep, ['mutation_i', 'mutation_j'])
        for fn in ('segments.tsv', 'truth_tree.tsv'): shutil.copy(f'{I}/{fn}', f'{O}/{fn}')
        shutil.copy(f'{I}/truth.tsv', f'{O}/truth_full.tsv')
        nf = sum(c == '0' for m, c in tc); nt = len(tc) - nf
        log.write(f'{v}\t{s}\t{nf}\t{sum(c == "0" and m in keep for m, c in tc)}\t{nt}\t{sum(c != "0" and m in keep for m, c in tc)}\n')
