"""Copy-linked reads (E1: real HG008 reads are copy-linked). Same trees, parameters and read seeds as gen_sets.py, with diplosim
copylinked-reads-20261221 (498ede4, bin/diplosim_rs_cl) and --read-copy-linked; writes <DATA>/sets_cl/<set>/s<seed>/r<r>/ . usage: python3 gen_sets_cl.py <set> ..."""
import csv, sys, os, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_sets as g
DATA = g.DATA
def one(S, seed, r):
    p = g.params(seed); W = f'{DATA}/sets_cl/{S}/s{seed}/r{r}'
    if os.path.exists(W + '/in/pairs.tsv'): return
    os.makedirs(W + '/work', exist_ok=True)
    c = g.cmd(seed, r, p, W + '/work/sim'); c[0] = DATA + '/bin/diplosim_rs_cl'; c = c[:-2] + ['--read-copy-linked'] + c[-2:]
    with open(W + '/work/sim.log', 'w') as f:
        subprocess.run(c, stdout=f, stderr=f, check=True)
        subprocess.run(['python3', '-I', g.CONV, W + '/work/sim', W + '/in'], stdout=f, stderr=f, check=True)
for S in sys.argv[1:]:
    for row in csv.DictReader(open(f'{os.path.dirname(os.path.abspath(__file__))}/sets/{S}.tsv'), delimiter='\t'):
        for r in range(3): one(S, int(row['seed']), r)
    print(S, 'done')
