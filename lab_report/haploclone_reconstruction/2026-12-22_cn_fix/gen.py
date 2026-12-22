"""10 new trees, no selection. usage: python3 gen.py   writes $DATA/sets_cl/N1/s<seed>/r<r>/{in,in_legacy,work} and N1.tsv"""
import csv, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261221')
import gen_sets as g
DATA = '/bip8_disk/boyu114/cn_fix_20261222_data'
def one(a):
    s, r = a; p = g.params(s); W = f'{DATA}/sets_cl/N1/s{s}/r{r}'; os.makedirs(W + '/work', exist_ok=True)
    c = g.cmd(s, r, p, W + '/work/sim'); c[0] = g.DATA + '/bin/diplosim_rs_cl'; c = c[:-2] + ['--read-copy-linked', '--cn-contiguous'] + c[-2:]
    with open(W + '/work/sim.log', 'w') as f:
        if subprocess.run(c, stdout=f, stderr=f).returncode: return False
        for out, extra in (('in', ['--cn-seed', str(s * 10 + r)]), ('in_legacy', ['--legacy-cn'])):
            subprocess.run(['python3', '-I', g.CONV, W + '/work/sim', f'{W}/{out}', *extra], stdout=f, stderr=f, check=True)
    return True
rows, seed = [], 280000
with ThreadPoolExecutor(3) as ex:
    while len(rows) < 10:
        seed += 1
        ok = list(ex.map(one, [(seed, r) for r in range(3)]))
        if not all(ok): print('SIMFAIL', seed, ok); continue
        cp = g.close_pairs(f'{DATA}/sets_cl/N1/s{seed}/r0'); b = min(cp, key=lambda c: abs(c[3] - c[4])) if cp else None
        rows.append(dict(set='N1', seed=seed, kind=b[0] if b else 'none', pair=f'{b[1]}/{b[2]}' if b else '', ccf=f'{b[3]}/{b[4]}' if b else '', nsnv=f'{b[5]}/{b[6]}' if b else '', **g.params(seed)))
with open(HERE + '/N1.tsv', 'w') as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
