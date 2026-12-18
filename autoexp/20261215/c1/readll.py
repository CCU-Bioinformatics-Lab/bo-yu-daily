"""C1 probe (outer 1): does an exact READ-LEVEL likelihood prefer the true tree where A7's composite likelihood does not?
Per read (diplosim truth read patterns, bad reads skipped, as in the analysed data): the read comes from one cell on its
haplotype; cell clone c ~ cell fractions f (ccf_c - sum ccf_children). Each SNV on the read's HP is present in c iff c is in
the subtree of the SNV's clone; observed alt w.p. 1-e1 if present else e2. SNVs of the other HP on the read are ignored.
L = sum_reads log sum_c f_c prod_s P(obs_s | c). Two hypotheses; cell fractions re-fitted by EM for each (tree + labels fixed):
  truth: true tree, true CCFs, true SNV->clone;   arm: the arm's tree (nwk), CCFs and labels (map.tsv).
Reports dL = L_truth - L_arm (> 0: read level prefers the truth) per tree, with the read counts by #SNVs.
usage: python3 readll.py <set_dir> <arm> <seed> [<seed> ...]"""
import sys, csv, re, collections
import numpy as np
E1, E2 = 0.014, 0.003
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


def parse_nwk(s):
    s = s.strip().rstrip(';'); s = s[1:s.rindex(')')]; par = {}
    def node(i):
        kids = []
        if s[i] == '(':
            i += 1
            while True:
                k, i = node(i); kids.append(k)
                if s[i] == ',': i += 1; continue
                if s[i] == ')': i += 1; break
        m = re.match(r'\d+', s[i:]); lab = int(m.group()); i += len(m.group())
        for k in kids: par[k] = lab
        return lab, i
    root, _ = node(0); par[root] = None
    return par


def model(par, ccf, z):
    """par: clone->parent (root None); ccf: clone->ccf; z: snv index -> clone. returns clones, f, presence(snv)->bool vec."""
    cl = list(par); f = np.array([ccf[c] - sum(ccf[k] for k in cl if par[k] == c) for c in cl])
    f = np.clip(f, 1e-6, None); f /= f.sum()
    def sub(c):
        out = {c}
        for k in cl:
            if par[k] == c: out |= sub(k)
        return out
    S = {c: sub(c) for c in cl}
    pres = {}
    for s, k in z.items(): pres[s] = np.array([c in S[k] for c in cl])
    return f, pres


def loglik(reads, f, pres, iters=60):
    """cell fractions f re-fitted by EM (tree and SNV labels fixed); returns max log-lik."""
    M = np.array([sum((np.log(np.where(pres[s], 1 - E1, E2)) if a else np.log(1 - np.where(pres[s], 1 - E1, E2)))
                      for s, a in obs) for obs in reads])  # reads x clones
    f = f.copy(); prev = -np.inf
    for _ in range(iters):
        A = M + np.log(np.clip(f, 1e-12, None)); m = A.max(1, keepdims=True); tot = m[:, 0] + np.log(np.exp(A - m).sum(1))
        L = tot.sum(); R = np.exp(A - tot[:, None]); f = R.mean(0)
        if L - prev < 1e-4: break
        prev = L
    return L


D, ARM = sys.argv[1], sys.argv[2]
for seed in sys.argv[3:]:
    W = f'{D}/s{seed}'
    reads = []; nc = collections.Counter()
    for r in tsv(f'{W}/work/sim/diplosim_read_patterns.tsv'):
        if r['bad'] == '1' or r['SNVS'] == '.': continue
        obs = [(int(x.split(':')[0]), x.split(':')[1] == '1') for x in r['SNVS'].split(',')]
        reads.append(obs); nc[min(len(obs), 3)] += 1
    tt = tsv(f'{W}/in/truth_tree.tsv')
    tpar = {r['clone']: (None if r['parent'] == 'root' else r['parent']) for r in tt}
    tccf = {r['clone']: float(r['true_ccf']) for r in tt}
    tz = {int(r['mutation_id'][1:]): r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    ft, pt = model(tpar, tccf, tz)
    pm = tsv(f'{W}/{ARM}_map.tsv'); apar = parse_nwk(open(f'{W}/{ARM}_map.nwk').read())
    accf = {}; az = {}
    for r in pm:
        k = int(r['clone_id']); accf[k] = float(r['ccf']); az[int(r['mutation_id'][1:])] = k
    for k in apar: accf.setdefault(k, 1.0)
    fa, pa = model(apar, accf, az)
    keep = [o for o in reads if all(s in pt and s in pa for s, _ in o)]
    Lt, La = loglik(keep, ft, pt), loglik(keep, fa, pa)
    print(f's{seed}\treads {len(keep)} (1:{nc[1]} 2:{nc[2]} >=3:{nc[3]})\tK_true {len(tpar)} K_arm {len(apar)}\tL_true {Lt:.1f}\tL_arm {La:.1f}\tdL {Lt - La:.1f}', flush=True)
