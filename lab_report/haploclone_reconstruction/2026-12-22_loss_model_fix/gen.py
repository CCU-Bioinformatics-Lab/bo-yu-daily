"""usage: python3 gen.py <set: pilot|test> <kind: near|chain> <n trees> <cond:draws> ...   -> $D/<set>/hg8r/<cond>/s<seed>/r<r>/in
near: a child of the trunk with CCF 0.90-0.97; T30 / T10 = it lost 30 / 10 Mb, C30e = merged into the trunk, which lost 30 Mb in all cells (copy-number error 0.10, 2 true clones); a copy number near 0 is not rounded to 0.
The near clone gets SMALL SNVs, the rest of its SNVs go to the trunk: random trees give it 66-426 of 1000, HG008's clade A has 3%.
T30c = T30 with called SNVs only (>= 3 alt reads); fake SNVs are thinned to the copies left (fix).
chain: close parent and child below the trunk, L30 / M30 / M30e as in ../2026-12-22_loss_evidence/gen.py."""
import csv, os, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
D, R = '/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222', '/bip8_disk/boyu114/main_work'; SIM = D + '/bin/diplosim_af'
START = {('near', 'pilot3'): 830000, ('chain', 'pilot3'): 860000, ('near', 'pilot'): 830000, ('near', 'test'): 840000, ('chain', 'pilot'): 860000, ('chain', 'test'): 870000}; HERE = os.path.dirname(os.path.abspath(__file__))
BASE = '--coverage 40 --read-length 20000 --snvs-per-mb 5 --min-tumour-purity 1 --max-tumour-purity 1 --read-patterns'.split()
CLEAN = '--bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0'.split()
HG8R = ('--read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --drop-bad-reads --depth-disp 0.2 --noise-profile ont '
        '--site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48 --artifact-frac 0.153 --artifact-from ' + R + '/autoexp/20261213/calib/fp_rates_clairs_tn.tsv').split()
NOSNAP = "import sys; p = sys.argv[1]; s = open(p).read(); a = 'CN_SNAP = 0.1\\n'; assert s.count(a) == s.count('if abs(x - k) < CN_SNAP:') == 1; sys.argv = sys.argv[1:]; exec(compile(s.replace(a, 'CN_SNAP = 0.1\\n').replace('if abs(x - k) < CN_SNAP:', 'if abs(x - k) < (CN_SNAP if k else 1e-9):'), p, 'exec'))"
SMALL = 30; LEVEL = {'clean': CLEAN, 'hg8r': HG8R}
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def draw(j):   # random tree -> design row, or None
    kind, seed = j
    W = f'{D}/trees/s{seed}'
    if not os.path.exists(W + '/in/truth_tree.tsv'):
        os.makedirs(W, exist_ok=True)
        c = [SIM, '--n-clones', '3', '--n-snv', '1000', '--coverage', '5', '--min-tumour-purity', '1', '--max-tumour-purity', '1', '--seed', str(seed), '--out', W + '/sim']
        if subprocess.run(c, capture_output=True).returncode or subprocess.run(['python3', '-I', R + '/tools/diplosim_to_haploclone.py', W + '/sim', W + '/in'], capture_output=True).returncode: return None
    tr = {x['clone']: x for x in t(W + '/in/truth_tree.tsv')}; sub = [c for c in tr if tr[c]['parent'] != 'root']
    if len(sub) != 2: return None
    if kind == 'near':   # a = the trunk's child with CCF 0.90-0.97, b = the other clone
        a = [c for c in sub if tr[c]['parent'] not in sub and .9 <= float(tr[c]['true_ccf']) <= .97]
        if len(a) != 1: return None
        a, b = a[0], next(c for c in sub if c != a[0]); n = [sum(x['clone'] == c for x in t(W + '/in/truth.tsv')) for c in (a, b)]
        if min(n) < 10 or float(tr[b]['true_ccf']) < .1: return None
        return dict(seed=seed, ccf_a=tr[a]['true_ccf'], ccf_b=tr[b]['true_ccf'], n_a=n[0], n_b=n[1], n_t=1000 - sum(n), hp=random.Random(seed).choice('AB'), par_b='A' if tr[b]['parent'] == a else 'T')
    if tr[sub[0]]['parent'] == sub[1]: sub.reverse()
    if tr[sub[1]]['parent'] != sub[0]: return None
    n = [sum(x['clone'] == c for x in t(W + '/in/truth.tsv')) for c in sub]; p, c = (float(tr[x]['true_ccf']) for x in sub)
    if p - c >= 0.10 or min(n) < 10 or not 0.1 <= c <= 0.9 or p >= 0.999: return None
    return dict(seed=seed, ccf_a=p, ccf_b=c, n_a=n[0], n_b=n[1], n_t=1000 - sum(n), hp=random.Random(seed).choice('AB'))
def design(x, cond):
    if cond[0] in 'TC':
        x = {**x, 'n_t': int(x['n_t']) + int(x['n_a']) - SMALL, 'n_a': SMALL}
        s, n = f"clone T root 1.0 {int(x['n_t']) + (int(x['n_a']) if cond[0] == 'C' else 0)}\n", 5 * int(cond[1:])
        if cond[0] == 'T': s += f"clone A T {x['ccf_a']} {x['n_a']}\n"
        return s + f"clone B {'A' if cond[0] == 'T' and x['par_b'] == 'A' else 'T'} {x['ccf_b']} {x['n_b']}\nevent {'A' if cond[0] == 'T' else 'T'} loss_{x['hp']} {n}\n"
    a, b, na, nb = float(x['ccf_a']), float(x['ccf_b']), int(x['n_a']), int(x['n_b'])
    s = f"clone T root 1.0 {x['n_t']}\n"; n = 5 * int(cond[1:])
    if cond[0] == 'M': s += f'clone A T {(a * na + b * nb) / (na + nb):.4f} {na + nb}\n'
    else: s += f'clone A T {a} {na}\nclone B A {b} {nb}\n'
    return s + (f"event {'B' if cond[0] == 'L' else 'A'} loss_{x['hp']} {n}\n" if n else '')
def fix(sim, I, seed, call):   # fake SNVs follow the copy number: diplosim gives them full depth on a haplotype that is gone; call: >= 3 alt reads
    rng = random.Random(seed); S = {'m' + x['VAR_POS']: x for x in t(sim + '/diplosim.tsv')}; rows = t(I + '/data_hp.tsv'); cn = {}; hit = {}; out = []
    if 'segment_id' not in rows[0] or 'cnm_hp1' not in rows[0]: return
    for x in rows:
        if S[x['mutation_id']]['CLUSTER'] != '0': cn[x['segment_id']] = [float(S[x['mutation_id']][c]) for c in ('CN_A', 'CN_B')]
    for x in rows:
        if S[x['mutation_id']]['CLUSTER'] == '0':
            for h, m in zip('12', cn[x['segment_id']]):
                if m < 1:
                    for k in ('ref_hp', 'alt_hp'): x[k + h] = sum(rng.random() < m for _ in range(int(x[k + h])))
                    hit.setdefault(x['mutation_id'], set()).add('HP' + h)
        a1, a2 = int(x['alt_hp1']), int(x['alt_hp2']); x['alt_counts'], x['ref_counts'] = a1 + a2, int(x['ref_hp1']) + int(x['ref_hp2']); x['snv_hp'] = 'HP1' if a1 > a2 else 'HP2' if a2 > a1 else 'NA'
        if a1 + a2 >= (3 if call else 1): out.append(x)
    P = t(I + '/pairs.tsv'); ok = {x['mutation_id'] for x in out}; keep = [p for p in P if {p['mutation_i'], p['mutation_j']} <= ok and all(p['hap'] not in hit.get(p[k], ()) for k in ('mutation_i', 'mutation_j'))]
    for f, v, cols in (('data_hp.tsv', out, list(rows[0])), ('pairs.tsv', keep, 'mutation_i mutation_j hap n11 n10 n01 n00'.split())):
        with open(f'{I}/{f}', 'w') as o: w = csv.DictWriter(o, cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(v)
def sim(j):
    S, lv, cond, x, r = j; c0 = cond.rstrip('ec'); W = f"{D}/{S}/{lv}/{cond}/s{x['seed']}/r{r}"; Q = f"{D}/{S}/{lv}/{c0}/s{x['seed']}/r{r}/work"
    if os.path.exists(W + '/in/truth_tree.tsv'): return None
    for d in (W, Q): os.makedirs(d, exist_ok=True)
    if not os.path.exists(Q + '/ok'):
        open(Q + '/d.tsv', 'w').write(design(x, c0))
        for k in range(8):   # a seed can draw the same position twice; diplosim then refuses it
            q = subprocess.run([SIM, '--design', Q + '/d.tsv', '--constant-multiplicity', 'false', '--cn-contiguous', *BASE, *LEVEL[lv], '--seed', str((int(x['seed']) * 10 + r) * 10 + k), '--out', Q + '/sim'], capture_output=True, text=True)
            if not q.returncode: open(Q + '/ok', 'w').write(str(k)); break
        else: return j, q.stderr[-300:]
    q = subprocess.run(['python3', '-I', *(['-c', NOSNAP] if cond[0] in 'TC' else []), R + '/tools/diplosim_to_haploclone.py', Q + '/sim', W + '/in', *(['--cn-error', '0.10'] if cond[-1] == 'e' else []), '--cn-seed', str(int(x['seed']) * 10 + r)], capture_output=True, text=True)
    if q.returncode: return j, q.stderr[-300:]
    fix(Q + '/sim', W + '/in', int(x['seed']) * 10 + r, cond[-1] == 'c'); return None
S, kind, N = sys.argv[1], sys.argv[2], int(sys.argv[3]); jobs = [x.split(':') for x in sys.argv[4:]]; tab = f'{HERE}/{S}_{kind}.tsv'   # jobs: cond:draws
if __name__ == '__main__':
    with ThreadPoolExecutor(30) as ex:
        if not os.path.exists(tab):
            rows, s = [], START[kind, S]
            while len(rows) < N:
                rows += [v for v in ex.map(draw, [(kind, q) for q in range(s + 1, s + 201)]) if v]; s += 200
            with open(tab, 'w') as f: w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows[:N])
            print(kind, S, 'seeds searched', s - START[kind, S])
        J = [(S, 'hg8r', c, x, r) for c, n in jobs for x in t(tab) for r in range(int(n))]
        bad = [v for v in ex.map(sim, J) if v]; print(kind, S, len(J), 'data sets,', len(bad), 'failed', bad[:3])
