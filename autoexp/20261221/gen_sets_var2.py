"""Exploration E2 / V2 (tag seg*: --cn-contiguous, CN as segments) (information needed): same trees as gen_sets.py with copy-linked reads (like gen_sets_cl.py) but read length x RL and depth x DP.
usage: python3 gen_sets_var.py <tag> <RL factor> <DP factor> <set> ...   writes <DATA>/sets_var/<tag>/<set>/s<seed>/r<r>/"""
import csv, sys, os, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_sets as g
tag, rl, dp = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
def one(S, seed, r):
    p = dict(g.params(seed)); p['read_length'] = int(p['read_length'] * rl); p['coverage'] = int(round(p['coverage'] * dp))
    W = f'{g.DATA}/sets_var/{tag}/{S}/s{seed}/r{r}'
    if os.path.exists(W + '/in/pairs.tsv'): return
    os.makedirs(W + '/work', exist_ok=True)
    c = g.cmd(seed, r, p, W + '/work/sim'); c[0] = g.DATA + '/bin/diplosim_rs_cl'; c = c[:-2] + ['--read-copy-linked'] + (['--cn-contiguous'] if tag.startswith('seg') else []) + c[-2:]
    with open(W + '/work/sim.log', 'w') as f:
        subprocess.run(c, stdout=f, stderr=f, check=True)
        subprocess.run(['python3', '-I', g.CONV, W + '/work/sim', W + '/in'], stdout=f, stderr=f, check=True)
for S in sys.argv[4:]:
    for row in csv.DictReader(open(f'{os.path.dirname(os.path.abspath(__file__))}/sets/{S}.tsv'), delimiter='\t'):
        for r in range(3): one(S, int(row['seed']), r)
    print(tag, S, 'done')
