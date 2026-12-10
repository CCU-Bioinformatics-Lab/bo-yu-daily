#!/usr/bin/env python3
"""Probe 7 variant of pcawg_obs2.py: env NOISE adds diplosim flags; env HPMODE=1 runs haploclone on data_hp.tsv (HP path).
Bold idea (autoexp 20261210b): single-sample observation model = actual reconstruction. For a random sample of PCAWG
tumours (seed 1), simulate a short-read-like bulk sample (no HP used) with true N = observed N + OFFSET, the tumour's truncal
fraction, 500 SNVs, depth 40, purity U(0.5, 0.9); run frozen haploclone on total read counts (data.tsv), MAP tree; record
reconstructed clones (CCF normalised by the largest clone). Output: <out>/obs_clones.tsv (tumor_id, n_true, n_obs, clone, ccf).
usage: pcawg_obs.py <out_dir> <n_tumours> <offset> <workers>"""
import csv, os, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
out, ntum, off, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
D = '/bip8_disk/boyu114/autoexp_20261210b_data'; B = f'{D}/bin/diplosim_full'; H = f'{D}/bin/haploclone_base'
CONV = '/bip8_disk/boyu114/main_work/autoexp/20261210b/abl/convert.py'
T = [r for r in csv.DictReader(open('/bip8_disk/boyu114/autoexp_20261210_data/real/trees/tumors.tsv'), delimiter='\t')
     if r['dataset'] == 'PCAWG_CliPP' and r['pass_filter'] == '1' and r['N'] not in ('', 'NA') and int(float(r['N'])) >= 2]
rng = random.Random(1); T = rng.sample(T, min(ntum, len(T)))
os.makedirs(f'{out}/work', exist_ok=True)
def one(i_r):
    i, r = i_r; tid = r['tumor_id']
    if i < int(os.environ.get('TMIN', '0')) or i >= int(os.environ.get('TMAX', '100000')): return []
    n = int(float(r['N'])) + off
    try: tf = min(0.95, max(0.05, float(r['truncal_fraction'])))
    except ValueError: tf = 0.5
    pur = random.Random(i).uniform(0.5, 0.9); w = f'{out}/work/t{i}'
    for t in range(5):
        ok = subprocess.run([B, '--n-clones', str(n), '--n-snv', os.environ.get('NSNV', '500'), '--prop-truncal-snvs', str(tf), '--coverage', os.environ.get('COVX', '40'),
                             '--min-tumour-purity', f'{pur:.3f}', '--max-tumour-purity', f'{pur:.3f}', '--seed', str(10000 + i + 1000 * t),
                             '--out', f'{w}/sim'] + os.environ.get('NOISE', '').split(), capture_output=True).returncode == 0
        if ok: break
    if not ok: return []
    subprocess.run(['python3', CONV, f'{w}/sim', f'{w}/in'], capture_output=True, env={**os.environ, 'CN_MODE': 'ceil'})
    subprocess.run([H, 'run', '-i', f'{w}/in/' + ('data_hp.tsv' if os.environ.get('HPMODE') == '1' else 'data.tsv'), '-o', f'{w}/run', '-d', 'binomial', '-b', os.environ.get('BURN', '200'), '-n', os.environ.get('NIT', '500'), '--seed', '1'], capture_output=True)
    subprocess.run([H, 'map', '-i', f'{w}/run', '-o', f'{w}/map.tsv', '-t', f'{w}/map.nwk'], capture_output=True)
    if not os.path.exists(f'{w}/map.tsv'): return []
    cc = {}
    for x in csv.DictReader(open(f'{w}/map.tsv'), delimiter='\t'): cc[x['clone_id']] = float(x['ccf'])
    m = max(cc.values()) or 1
    return [(tid, n, len(cc), c, v / m) for c, v in cc.items()]
with ThreadPoolExecutor(W) as ex:
    rows = [x for res in ex.map(one, enumerate(T)) for x in res]
with open(f'{out}/obs_clones.tsv', 'w') as f:
    f.write('tumor_id\tn_true\tn_obs\tclone\tccf\n')
    for x in rows: f.write('\t'.join(map(str, x)) + '\n')
print('done', len(set(x[0] for x in rows)), 'tumours')
