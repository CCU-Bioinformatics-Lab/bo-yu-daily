"""Review experiments (closing): same trees as gen_sets.py, copy-linked reads, with one change per tag:
den4 = SNV density x4 (snvs_per_mb), art1 = ONT artefact fraction 1% (hidden --artifact-frac). usage: python3 gen_sets_rev.py <tag> <set> ..."""
import csv, sys, os, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_sets as g
tag = sys.argv[1]
def one(S, seed, r):
    p = dict(g.params(seed))
    if tag == 'den4': p['snvs_per_mb'] = round(p['snvs_per_mb'] * 4, 3)
    W = f'{g.DATA}/sets_var/{tag}/{S}/s{seed}/r{r}'
    if os.path.exists(W + '/in/pairs.tsv'): return
    os.makedirs(W + '/work', exist_ok=True)
    c = g.cmd(seed, r, p, W + '/work/sim'); c[0] = g.DATA + '/bin/diplosim_rs_cl'
    extra = ['--read-copy-linked'] + (['--artifact-frac', '0.01'] if tag == 'art1' and p['platform'] == 'ont' else [])
    c = c[:-2] + extra + c[-2:]
    with open(W + '/work/sim.log', 'w') as f:
        subprocess.run(c, stdout=f, stderr=f, check=True)
        subprocess.run(['python3', '-I', g.CONV, W + '/work/sim', W + '/in'], stdout=f, stderr=f, check=True)
for S in sys.argv[2:]:
    for row in csv.DictReader(open(f'{os.path.dirname(os.path.abspath(__file__))}/sets/{S}.tsv'), delimiter='\t'):
        for r in range(3):
            try: one(S, int(row['seed']), r)
            except Exception as e: print('SIMFAIL', tag, S, row['seed'], r, flush=True)
    print(tag, S, 'done')
