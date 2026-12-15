"""Search failure or model failure? (autoexp 20261215 bottleneck H-c)
For each tree: F of the A7 objective (frozen sc7od.py, Rv 4.72) at (a) the arm's output (its tree + labels as EM start)
and (b) the TRUE tree + true labels as EM start, same K = true K when the arm's K is right. dF = F_true - F_arm > 0 means
A7's model prefers the truth but its greedy search did not reach it (search failure); dF <= 0 means the model itself
prefers the wrong answer (model / information limit).
usage: python3 oracle_f.py <set_dir> <seed0> <arm> <seed list file or 'all'>"""
import sys, os, csv, re
os.environ.setdefault('SC7_E', '0.016')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261215/m1')
import m1  # loads A7 module with the NA-safe loader
import numpy as np
A = m1.A; A.RV = 4.72; EPS = 0.014
D, S0, ARM, SL = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
seeds = range(S0, S0 + 120) if SL == 'all' else [int(x) for x in open(SL).read().split()]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


def parse_nwk(s):
    """'((1(2)0)root;' style from sc7od: node = '(kids)k' or 'k'. returns {child: parent}."""
    s = s.strip().rstrip(';'); s = s[1:s.rindex(')')]  # strip outer '(...)root'
    par = {}; stack = []; i = 0; pending = []
    # recursive descent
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
    root, _ = node(0); par[root] = -1
    return par


for s in seeds:
    W = f'{D}/s{s}'
    ids, a, n, pairs = A.load(W)
    P = np.array(pairs, float).reshape(-1, 6)
    st = A.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = A.Data(a, n, P[:, 2:], st)
    # arm
    pm = {r['mutation_id']: int(r['clone_id']) for r in tsv(f'{W}/{ARM}_map.tsv')}
    pp = parse_nwk(open(f'{W}/{ARM}_map.nwk').read())
    K = len(pp); za = np.array([pm[m] for m in ids])
    fa = A.em(d, [pp[k] for k in range(K)], EPS, z0=za)
    # truth: relabel trunk -> 0, others in BFS order
    tt = tsv(f'{W}/in/truth_tree.tsv'); tl = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    tpar = {r['clone']: r['parent'] for r in tt}; root = [c for c, p in tpar.items() if p == 'root'][0]
    order = [root]; i = 0
    while i < len(order):
        order += [c for c, p in tpar.items() if p == order[i]]; i += 1
    present = [c for c in order if c in set(tl.values()) or c == root]
    idx = {c: j for j, c in enumerate(present)}
    def up(c):
        while c not in idx: c = tpar[c]
        return c
    tparl = [-1] + [idx[up(tpar[c])] for c in present[1:]]
    zt = np.array([idx[up(tl[m])] for m in ids])
    ft = A.em(d, tparl, EPS, z0=zt)
    print(f's{s}\tK_arm {K}\tK_true {len(present)}\tF_arm {fa.F:.1f}\tF_true {ft.F:.1f}\tdF {ft.F - fa.F:.1f}', flush=True)
