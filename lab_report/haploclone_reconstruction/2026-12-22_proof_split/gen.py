"""usage: python3 gen.py <set: pilot|test> <levels> <draws>   10 trees with a close sibling pair; $DATA/<set>/<level>/s<seed>/r<r>/in"""
import csv, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
DATA, R = '/bip8_disk/boyu114/proof_split_20261222_data', '/bip8_disk/boyu114/main_work'; SIM = '/bip8_disk/boyu114/autoexp_20261221_data/bin/diplosim_rs_cl'
START = {'pilot': 400000, 'test': 500000, 'chain': 600000}; HERE = os.path.dirname(os.path.abspath(__file__))
ONT = '--read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --depth-disp 0.2 --noise-profile ont'.split()
OLD = '--site-error-disp 2 --site-error-outlier-frac 0.013'.split()
LEVEL = {'clean': '--bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0'.split(), 'err': ONT + OLD + ['--artifact-frac', '0'], 'ont': ONT + OLD, 'hg8': ONT + OLD + ['--artifact-frac', '0.153', '--artifact-from', R + '/autoexp/20261213/calib/fp_rates_clairs_tn.tsv']}
LEVEL['hg8r'] = [q for q in LEVEL['hg8'] if q not in OLD] + '--site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48'.split()   # site errors of true 1+1 regions (autoexp 20261218 real11), replacing disp 2 / 1.3%
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def sim(a):
    S, lv, s, r = a; W = f'{DATA}/{S}/{lv}/s{s}/r{r}'
    if os.path.exists(W + '/in/truth_tree.tsv'): return W
    os.makedirs(W + '/work', exist_ok=True)
    c = [DATA + '/bin/diplosim_af' if lv.startswith('hg8') else SIM, *'--n-clones 3 --n-snv 1000 --snvs-per-mb 5 --coverage 40 --read-length 20000 --min-tumour-purity 1 --max-tumour-purity 1 --read-patterns'.split(), '--seed', str(s), '--read-seed', str(int(s) * 10 + r), *LEVEL[lv], '--out', W + '/work/sim']
    with open(W + '/work/sim.log', 'w') as f:
        ok = not subprocess.run(c, stdout=f, stderr=f).returncode and not subprocess.run(['python3', '-I', R + '/tools/diplosim_to_haploclone.py', W + '/work/sim', W + '/in'], stdout=f, stderr=f).returncode
    return W if ok else None
def pair(W, S):
    tr = {x['clone']: x for x in t(W + '/in/truth_tree.tsv')}; sub = [c for c in tr if tr[c]['parent'] != 'root']
    if len(sub) != 2: return None
    if S == 'chain':   # a = parent, b = child
        if tr[sub[0]]['parent'] == sub[1]: sub.reverse()
        if tr[sub[1]]['parent'] != sub[0]: return None
    elif tr[sub[0]]['parent'] != tr[sub[1]]['parent']: return None
    n = [sum(x['clone'] == c for x in t(W + '/in/truth.tsv')) for c in sub]; g = abs(float(tr[sub[0]]['true_ccf']) - float(tr[sub[1]]['true_ccf']))
    return dict(a=sub[0], b=sub[1], ccf_a=tr[sub[0]]['true_ccf'], ccf_b=tr[sub[1]]['true_ccf'], n_a=n[0], n_b=n[1]) if g < 0.10 and min(n) >= 50 else None
S, levels, draws = sys.argv[1], sys.argv[2].split(), range(int(sys.argv[3])); tab = f'{HERE}/{S}.tsv'
with ThreadPoolExecutor(20) as ex:
    if not os.path.exists(tab):
        rows, s = [], START[S]
        while len(rows) < 10:
            batch = list(range(s + 1, s + 41)); s += 40
            for q, W in zip(batch, ex.map(sim, [(S, 'clean', q, 0) for q in batch])):
                p = pair(W, S) if W else None
                if p and len(rows) < 10: rows.append(dict(seed=q, **p))
        with open(tab, 'w') as f: w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    jobs = [(S, lv, x['seed'], r) for lv in levels for x in t(tab) for r in draws]
    for j, W in zip(jobs, ex.map(sim, jobs)):
        q = W and pair(W, S); x = next(x for x in t(tab) if x['seed'] == j[2])
        if not q or q['a'] != x['a'] or q['ccf_a'] != x['ccf_a']: print('PROBLEM', j, q)
