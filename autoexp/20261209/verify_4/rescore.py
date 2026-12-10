"""Rescore try12/try13 dirs with score_clusters.score (read-only import) and compare with score.tsv;
over-split trees and trunk split (>=2 clusters each holding >=10% of true trunk SNVs; also majority-trunk clusters)."""
import csv, sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b')
import score_clusters as S
B = '/bip8_disk/boyu114/main_work/autoexp/20261209'; R = '/bip8_disk/boyu114/autoexp_20261209_data'
runs = {}
for r in ('0.006', '0.012'):
    for m in ('auto', '0.006', '0.012', '0.02'):
        for c in ('c3', 'c5'): runs[f'run_try12_r{r}_{m}_{c}'] = f'{R}/leak_r{r}/{c}'
for t, g in (('l06c3', 'leak_r0.006/c3'), ('l06c5', 'leak_r0.006/c5'), ('l12c3', 'leak_r0.012/c3'), ('l12c5', 'leak_r0.012/c5'),
             ('h06c3', 'hprho_0.006/c3'), ('h06c5', 'hprho_0.006/c5'), ('n0c3', 'noise_r0/c3')):
    runs[f'run_try13_{t}'] = f'{R}/{g}'
for run, IN in runs.items():
    old = {int(x['seed']): x for x in csv.DictReader(open(f'{B}/{run}/score.tsv'), delimiter='\t')}
    mism = over = tsplit = tsplit_maj = 0; det = comp = 0; tsl = []
    for s in range(951, 971):
        x = S.score(IN, f'{B}/{run}', s)
        if any(str(x[k]) != old[s][k] for k in x if k != 'seed'): mism += 1
        det += x['detect_ok']; comp += x['compat_ok']
        if x['k_pre'] > x['k_detect']:
            over += 1
            tr = {q['mutation_id'] for q in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t') if float(q['true_ccf']) >= 0.999}
            cl = {q['mutation_id']: q['cluster_id'] for q in csv.DictReader(open(f'{B}/{run}/clusters_s{s}.tsv'), delimiter='\t')}
            n_tr = collections.Counter(cl[m] for m in tr if m in cl); tot = collections.Counter(cl.values())
            big = sum(1 for c, v in n_tr.items() if v >= 0.1 * len(tr)); maj = sum(1 for c, v in n_tr.items() if v > 0.5 * tot[c])
            tsplit += big >= 2; tsplit_maj += maj >= 2
            if big >= 2: tsl.append(s)
    print(f'{run}: det {det} comp {comp} mismatch_vs_file {mism} over {over} trunk_split(>=10%) {tsplit} trunk_split(majority) {tsplit_maj} seeds {tsl}')
