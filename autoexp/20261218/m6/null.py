"""Where does the wide null come from? K=2 fit of one tree; T(2->3) on the data and on 24 null draws, for: M5, M6 (no double counting), no pairs.
usage: python3 null.py <W>"""
import sys, os, importlib.util
import numpy as np
W = sys.argv[1]; out = []
for tag in ('M5', 'M6', 'nopair'):
    os.environ['M6_OFF'] = '1' if tag == 'M5' else '0'
    if 'm' not in globals(): sys.path.insert(0, 'autoexp/20261218/m6'); import m6 as m
    A = m.A; ids, a, n, pairs = A.load(W); P = np.array(pairs, float).reshape(-1, 6); P = P[P[:, 2:].sum(1) > 0] if tag != 'nopair' else np.hstack([P[:1, :2], np.zeros((1, 4))])
    st = A.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = A.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(1)
    f = m.em(d, [-1], m.EA, c=[1.0], w=[1.0]); f2 = A.fit_next(d, f, m.EA, rng); T = 2 * (A.fit_next(d, f2, m.EA, rng).F - f2.F); nul = []
    for _ in range(24):
        db = m.simulate(d, f2, m.EA, rng); b = m.em(db, f2.par, m.EA, c=f2.c, w=f2.w); nul.append(2 * (A.fit_next(db, b, m.EA, rng).F - b.F))
    out.append(f'{tag}: T {T:.1f} null median {np.median(nul):.1f} q90 {np.quantile(nul, .9):.1f} max {max(nul):.1f}')
print(W.split('/')[-1], ' | '.join(out), flush=True)
