"""Score bold X1: S3' (subclone CCF KS, stratified by observed N 2 / 3 / 4+, weighted by real counts) of reconstructed
simulated tumours vs real PCAWG CliPP; also trivial Uniform(0.2,0.6) and the raw true-tree CCFs (no reconstruction).
usage: score_pcawg_obs.py <obs_dir>"""
import csv, sys, collections, random
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210b/tree_eval')
R = '/bip8_disk/boyu114/autoexp_20261210_data/real/trees/'
def ks(x, y):
    if not x or not y: return float('nan')
    x, y = sorted(x), sorted(y); i = j = 0; d = 0.0
    while i < len(x) and j < len(y):
        v = min(x[i], y[j])
        while i < len(x) and x[i] <= v: i += 1
        while j < len(y) and y[j] <= v: j += 1
        d = max(d, abs(i / len(x) - j / len(y)))
    return d
st = lambda n: '2' if n <= 2 else ('3' if n == 3 else '4+')
real = collections.defaultdict(list); nby = collections.Counter()
cl = collections.defaultdict(list)
for r in csv.DictReader(open(R + 'clones.tsv'), delimiter='\t'):
    if r['dataset'] == 'PCAWG_CliPP': cl[r['tumor_id']].append(r)
for t, v in cl.items():
    n = len(v)
    for r in v:
        if r['is_trunk'] != '1' and r['ccf'] not in ('', 'NA'): real[st(n)].append(float(r['ccf']))
sim = collections.defaultdict(list); unif = collections.defaultdict(list); rng = random.Random(1)
nobs = collections.Counter()
by_t = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1] + '/obs_clones.tsv'), delimiter='\t'): by_t[r['tumor_id']].append(r)
for t, v in by_t.items():
    n = int(v[0]['n_obs']); nobs[n] += 1
    cc = sorted((float(r['ccf']) for r in v), reverse=True)[1:]
    sim[st(n)] += cc; unif[st(n)] += [rng.uniform(0.2, 0.6) for _ in cc]
def s3p(S):
    tot = sum(len(x) for x in real.values()); return sum(len(real[k]) / tot * (ks(real[k], S.get(k, [])) if S.get(k) else 1.0) for k in real)
q = lambda x: [round(sorted(x)[int(f * (len(x) - 1))], 2) for f in (0.1, 0.5, 0.9)] if x else []
print('observed N distribution (sim):', dict(sorted(nobs.items())), ' n_true = N_real + offset')
for k in sorted(real): print(f'stratum {k}: real n={len(real[k])} q10/50/90={q(real[k])} | sim n={len(sim[k])} q={q(sim[k])}')
print(f"S3' reconstructed {s3p(sim):.3f}   trivial U(0.2,0.6) {s3p(unif):.3f}")
