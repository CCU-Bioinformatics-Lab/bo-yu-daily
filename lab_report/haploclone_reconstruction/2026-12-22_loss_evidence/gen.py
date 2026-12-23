"""usage: python3 gen.py <set: pilot|test> <n trees> "<conditions>" "<levels>" "<draws>"
Parent-child trees with a close CCF (both not the trunk, gap < 0.10, >= 10 SNVs each, child CCF 0.1-0.9), taken in seed order from
diplosim's random 3-clone trees, then redrawn from a design file with one contiguous copy loss.
conditions: L10 / L30 = the child lost one HP over 50 / 150 SNV positions (10 / 30 Mb); P30 = the parent (with its child) lost it;
N0 = no loss; M30 = control with TWO true clones: parent and child merged at their SNV-weighted CCF, and that clone lost 30 Mb.
levels: clean (no read errors, no fake SNVs), hg8r (ONT read errors, site errors of real 1+1 regions, HG008-calibrated fake SNVs).
Suffix e on a condition (L30e, M30e): the same reads, copy-number caller error 0.10 instead of 0.03.   -> $D/<set>/<level>/<cond>/s<seed>/r<r>/in"""
import csv, os, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
D, R = '/bip8_disk/boyu114/autoexp_runs/data/loss_evidence_20261222', '/bip8_disk/boyu114/main_work'; SIM = D + '/bin/diplosim_af'
START = {'pilot': 810000, 'test': 820000}; HERE = os.path.dirname(os.path.abspath(__file__))
BASE = '--coverage 40 --read-length 20000 --snvs-per-mb 5 --min-tumour-purity 1 --max-tumour-purity 1 --read-patterns'.split()
CLEAN = '--bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0'.split()
HG8R = ('--read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --depth-disp 0.2 --noise-profile ont '
        '--site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48 --artifact-frac 0.153 --artifact-from ' + R + '/autoexp/20261213/calib/fp_rates_clairs_tn.tsv').split()
LEVEL = {'clean': CLEAN, 'hg8r': HG8R}
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def draw(seed):   # random tree -> design row, or None
    W = f'{D}/trees/s{seed}'
    if not os.path.exists(W + '/in/truth_tree.tsv'):
        os.makedirs(W, exist_ok=True)
        c = [SIM, '--n-clones', '3', '--n-snv', '1000', '--coverage', '5', '--min-tumour-purity', '1', '--max-tumour-purity', '1', '--seed', str(seed), '--out', W + '/sim']
        if subprocess.run(c, capture_output=True).returncode or subprocess.run(['python3', '-I', R + '/tools/diplosim_to_haploclone.py', W + '/sim', W + '/in'], capture_output=True).returncode: return None
    tr = {x['clone']: x for x in t(W + '/in/truth_tree.tsv')}; sub = [c for c in tr if tr[c]['parent'] != 'root']
    if len(sub) != 2: return None
    if tr[sub[0]]['parent'] == sub[1]: sub.reverse()
    if tr[sub[1]]['parent'] != sub[0]: return None
    n = [sum(x['clone'] == c for x in t(W + '/in/truth.tsv')) for c in sub]; p, c = (float(tr[x]['true_ccf']) for x in sub)
    if p - c >= 0.10 or min(n) < 10 or not 0.1 <= c <= 0.9 or p >= 0.999: return None
    return dict(seed=seed, ccf_a=p, ccf_b=c, n_a=n[0], n_b=n[1], n_t=1000 - sum(n), hp=random.Random(seed).choice('AB'))
def design(x, cond):
    a, b, na, nb = float(x['ccf_a']), float(x['ccf_b']), int(x['n_a']), int(x['n_b'])
    s = f"clone T root 1.0 {x['n_t']}\n"; n = 5 * int(cond[1:])
    if cond[0] == 'M': s += f'clone A T {(a * na + b * nb) / (na + nb):.4f} {na + nb}\n'
    else: s += f'clone A T {a} {na}\nclone B A {b} {nb}\n'
    return s + (f"event {'B' if cond[0] == 'L' else 'A'} loss_{x['hp']} {n}\n" if n else '')
def sim(j):
    S, lv, cond, x, r = j; c0 = cond.rstrip('e'); W = f"{D}/{S}/{lv}/{cond}/s{x['seed']}/r{r}"; Q = f"{D}/{S}/{lv}/{c0}/s{x['seed']}/r{r}/work"
    if os.path.exists(W + '/in/truth_tree.tsv'): return None
    for d in (W, Q): os.makedirs(d, exist_ok=True)
    if not os.path.exists(Q + '/ok'):
        open(Q + '/d.tsv', 'w').write(design(x, c0))
        for k in range(8):   # a seed can draw the same position twice; diplosim then refuses it
            q = subprocess.run([SIM, '--design', Q + '/d.tsv', '--constant-multiplicity', 'false', '--cn-contiguous', *BASE, *LEVEL[lv], '--seed', str((int(x['seed']) * 10 + r) * 10 + k), '--out', Q + '/sim'], capture_output=True, text=True)
            if not q.returncode: open(Q + '/ok', 'w').write(str(k)); break
        else: return j, q.stderr[-300:]
    q = subprocess.run(['python3', '-I', R + '/tools/diplosim_to_haploclone.py', Q + '/sim', W + '/in', *(['--cn-error', '0.10'] if cond[-1] == 'e' else []), '--cn-seed', str(int(x['seed']) * 10 + r)], capture_output=True, text=True)
    return (j, q.stderr[-300:]) if q.returncode else None
S, N, conds, levels, draws = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(), sys.argv[4].split(), sys.argv[5].split(); tab = f'{HERE}/{S}.tsv'
with ThreadPoolExecutor(20) as ex:
    if not os.path.exists(tab):
        rows, s = [], START[S]
        while len(rows) < N:
            rows += [v for v in ex.map(draw, range(s + 1, s + 101)) if v]; s += 100
        with open(tab, 'w') as f: w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows[:N])
    jobs = [(S, lv, c, x, int(r)) for c in conds for lv in levels for x in t(tab) for r in draws]
    bad = [v for v in ex.map(sim, jobs) if v]; print(len(jobs), 'jobs,', len(bad), 'failed', bad[:3])
