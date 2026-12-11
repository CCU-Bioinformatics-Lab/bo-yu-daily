"""Surprise 5 diagnosis: per SNV class (1+1 vs CN-event position; own-HP copies), share of SNVs whose cluster's majority
clone differs from their own clone, per feature. usage: loh_diag.py <design dir glob> <features comma>"""
import csv, glob, sys, collections
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for F in sys.argv[2].split(','):
    bad = collections.Counter(); tot = collections.Counter()
    for W in sorted(glob.glob(sys.argv[1])):
        for f in glob.glob(f'{W}/{F}/clusters/clusters_s*.tsv'):
            s = f.split('_s')[-1][:-4]; I = f'{W}/in/in{s}'
            tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
            hp = {r['mutation_id']: r for r in tsv(f'{I}/data_hp.tsv')}
            cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
            maj = {}
            byc = collections.defaultdict(collections.Counter)
            for m, c in cl.items(): byc[c][tc[m]] += 1
            maj = {c: x.most_common(1)[0][0] for c, x in byc.items()}
            for m, c in cl.items():
                r = hp[m]; ev = (r['cn_hp1'], r['cn_hp2']) != ('1', '1')
                h = r['snv_hp']; own = r['cn_hp' + h[-1]] if h in ('HP1', 'HP2') else 'NA'
                k = ('event' if ev else '1+1', 'own' + own, 'trunk' if tc[m] == '1' else 'sub')
                tot[k] += 1; bad[k] += maj[c] != tc[m]
    print(F)
    for k in sorted(tot): print('  ', k, tot[k], f'{bad[k] / tot[k]:.2f}')
