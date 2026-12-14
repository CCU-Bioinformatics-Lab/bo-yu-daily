#!/usr/bin/env python3
"""M1 oracle (autoexp 20261213b): does a per-SNV methylation term pick the TRUE tree shape among sum-rule-compatible shapes?
Simulation (extends autoexp/20261212/addmeth.py, HG008 params SC 0.045, SR 0.15, SS 0.02): clone shift delta_c =
delta_parent + (N(0,SC) w.p. PNEW else 0), trunk 0. SNV of clone c on HP h: alt reads from cells of subtree(c), same-HP
ref reads from tumour cells outside it (purity 1), exclusive-CCF weighted. Model 'diff': observation d = mean(alt) - mean(ref)
~ N(a_i . delta, v_i), v_i = SR^2 (1/na + 1/nr) + SS^2 (site baseline cancels in the difference); NA if na or nr = 0.
Model per (clusters, cluster CCFs, shape): a_i = subtree-mix - complement-mix weights of the SNV's cluster; prior
delta ~ Brownian along the shape's edges (per-edge var SC^2, trunk 0); integrate delta -> log marginal likelihood.
Model 'absSB' (exploratory, SB uncalibrated): alt and ref means kept separately with a per-site baseline
(SD SB, shared by the site's alt/ref) and a global baseline b integrated out; trunk (alt-only) sites then inform b + tumour mean.
Arms: (a) true clusters + true CCFs, (b) baseline h1 clusters + haploclone CCFs. Controls: most-branching rule;
null1 = true deltas permuted across non-trunk clones before simulating; null2 = d permuted across SNVs.
usage: m1_oracle.py <out.tsv>   (reads /bip8_disk/boyu114/autoexp_20261213b_data/tune; writes nothing there)"""
import csv, glob, sys, collections, numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from feasible_trees import feasible
SC, SR, SS = 0.045, 0.15, 0.02
SB_SIM = 0.15  # site-to-site SD of whole-read mean 5mC: NOT calibrated (HG008 tables deleted); only used by the abs model
SB_FIT = (0.05, 0.15)
D = '/bip8_disk/boyu114/autoexp_20261213b_data/tune'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))

def kids_of(par, nodes): return {c: [k for k in nodes if par.get(k) == c] for c in nodes}
def subtree(c, kids): return [c] + [x for k in kids[c] for x in subtree(k, kids)]

def mix_vectors(par, root, ccf, nodes):
    """per cluster: weight vector over nodes (alt mix minus ref mix), excluding trunk (delta 0)."""
    kids = kids_of(par, nodes)
    exc = {c: max(ccf[c] - sum(ccf[k] for k in kids[c]), 1e-3) for c in nodes}
    idx = [c for c in nodes if c != root]
    out = {}
    for c in nodes:
        S = set(subtree(c, kids)); O = [x for x in nodes if x not in S]
        ws = sum(exc[x] for x in S); wo = sum(exc[x] for x in O)
        a = np.array([(exc[x] / ws if x in S else 0.0) - (exc[x] / wo if (x in O and wo > 0) else 0.0) for x in idx])
        out[c] = a
    return out, idx

def prior_cov(par, root, idx):
    anc = {}
    for c in idx:
        p, s = c, set()
        while p != root: s.add(p); p = par[p]
        anc[c] = s
    return SC ** 2 * np.array([[len(anc[c] & anc[d]) for d in idx] for c in idx], float)

def logml(stats, par, root, ccf, nodes):
    """stats: cluster -> (sum 1/v, sum d/v, sum d^2/v, n, sum log v). Returns log marginal likelihood (delta integrated)."""
    A, idx = mix_vectors(par, root, ccf, nodes)
    S0 = prior_cov(par, root, idx); k = len(idx)
    P = np.zeros((k, k)); b = np.zeros(k); base = 0.0
    for c, (W, Sd, Sdd, n, slv) in stats.items():
        P += W * np.outer(A[c], A[c]); b += Sd * A[c]
        base += -0.5 * (Sdd + slv + n * np.log(2 * np.pi))
    M = np.eye(k) + S0 @ P                       # |I + S0 P|
    Q = np.linalg.solve(np.linalg.inv(S0) + P, b) if k else b
    return base + 0.5 * b @ Q - 0.5 * np.linalg.slogdet(M)[1]

def sim_obs(rows, tclone, tpar, tccf, delta, rng):
    """per SNV: (alt mean, var, ref mean or None, var). Site baseline beta_i ~ N(0.55, SB_SIM^2) shared by alt and ref
    reads of the site (cancels in d). Read noise SR, per-site extra SS split over the two means."""
    nodes = list(tpar); kids = kids_of(tpar, nodes)
    exc = {c: tccf[c] - sum(tccf[k] for k in kids[c]) for c in nodes}
    ma, mr = {}, {}
    for c in nodes:
        S = set(subtree(c, kids)); O = [x for x in nodes if x not in S]
        ws = sum(exc[x] for x in S); wo = sum(exc[x] for x in O)
        ma[c] = sum(exc[x] * delta[x] for x in S) / ws if ws > 0 else 0.0
        mr[c] = sum(exc[x] * delta[x] for x in O) / wo if wo > 0 else 0.0
    out = {}
    for r in rows:
        if r['snv_hp'] not in ('HP1', 'HP2'): continue
        h = r['snv_hp'][-1]; na, nr = int(r['alt_hp' + h]), int(r['ref_hp' + h])
        if na == 0: continue
        c = tclone[r['mutation_id']]; beta = rng.normal(0.55, SB_SIM)
        va = SR ** 2 / na + SS ** 2 / 2; a = rng.normal(beta + ma[c], np.sqrt(va))
        if nr > 0:
            vr = SR ** 2 / nr + SS ** 2 / 2; b = rng.normal(beta + mr[c], np.sqrt(vr))
        else: b, vr = None, None
        out[r['mutation_id']] = (a, va, b, vr)
    return out

def to_d(obs): return {m: (a - b, va + vr) for m, (a, va, b, vr) in obs.items() if b is not None}

def abs_stats(obs, cl, SB):
    """per cluster: 2x2 sum C^-1, 2-vec sum C^-1 y, scalar y'C^-1 y, sum logdet C, n; alt-only sites use the [0] slot."""
    st = {}
    for m, (a, va, b, vr) in obs.items():
        if m not in cl: continue
        c = cl[m]
        if c not in st: st[c] = [np.zeros((2, 2)), np.zeros(2), 0.0, 0.0, 0]
        if b is None:
            Ci = np.array([[1 / (va + SB ** 2), 0], [0, 0]]); y = np.array([a, 0.0]); ld = np.log(va + SB ** 2); k = 1
        else:
            C = np.array([[va + SB ** 2, SB ** 2], [SB ** 2, vr + SB ** 2]]); Ci = np.linalg.inv(C); y = np.array([a, b]); ld = np.linalg.slogdet(C)[1]; k = 2
        x = st[c]; x[0] += Ci; x[1] += Ci @ y; x[2] += y @ Ci @ y; x[3] += ld; x[4] += k
    return st

def logml_abs(st, par, root, ccf, nodes):
    """theta = (b, delta); prior b ~ N(0.55, 0.3^2), delta Brownian. alt mean = b + mixS.delta, ref mean = b + mixO.delta."""
    kids = kids_of(par, nodes)
    exc = {c: max(ccf[c] - sum(ccf[k] for k in kids[c]), 1e-3) for c in nodes}
    idx = [c for c in nodes if c != root]; k = len(idx) + 1
    P0 = np.zeros((k, k)); P0[0, 0] = 0.3 ** 2; P0[1:, 1:] = prior_cov(par, root, idx); m0 = np.zeros(k); m0[0] = 0.55
    H = np.zeros((k, k)); g = np.zeros(k); q = 0.0; base = 0.0
    for c, (Ci, Cy, yCy, ld, n) in st.items():
        S = set(subtree(c, kids)); O = [x for x in nodes if x not in S]
        ws = sum(exc[x] for x in S); wo = sum(exc[x] for x in O)
        X = np.zeros((2, k)); X[:, 0] = 1
        X[0, 1:] = [exc[x] / ws if x in S else 0.0 for x in idx]
        X[1, 1:] = [exc[x] / wo if (x in O and wo > 0) else 0.0 for x in idx]
        H += X.T @ Ci @ X; g += X.T @ Cy; q += yCy; base += -0.5 * (ld + n * np.log(2 * np.pi))
    # y = X theta + e, theta ~ N(m0, P0): shift y by X m0 -> work with theta' = theta - m0
    # log ML = base - 0.5[ q' - g'^T (P0^-1 + H)^-1 g' ] - 0.5 log|I + P0 H|, q' = q - 2 m0.g + m0 H m0, g' = g - H m0
    gp = g - H @ m0; qp = q - 2 * m0 @ g + m0 @ H @ m0
    return base - 0.5 * (qp - gp @ np.linalg.solve(np.linalg.inv(P0) + H, gp)) - 0.5 * np.linalg.slogdet(np.eye(k) + P0 @ H)[1]

def cluster_stats(dobs, cl):
    st = collections.defaultdict(lambda: [0.0, 0.0, 0.0, 0, 0.0])
    for m, (d, v) in dobs.items():
        if m not in cl: continue
        s = st[cl[m]]; s[0] += 1 / v; s[1] += d / v; s[2] += d * d / v; s[3] += 1; s[4] += np.log(v)
    return {c: tuple(s) for c, s in st.items()}

def pooled_se(rows, cl):
    a, dd = collections.Counter(), collections.Counter()
    for r in rows:
        if r['snv_hp'] not in ('HP1', 'HP2') or r['mutation_id'] not in cl: continue
        h = r['snv_hp'][-1]; c = cl[r['mutation_id']]
        a[c] += int(r['alt_hp' + h]); dd[c] += int(r['alt_hp' + h]) + int(r['ref_hp' + h])
    return {c: np.sqrt(max(a[c] / dd[c] * (1 - a[c] / dd[c]), 1e-4) / dd[c]) if dd[c] else 0.05 for c in set(cl.values())}

def nleaves(par, nodes): return sum(1 for c in nodes if c not in par.values())
def depth_sum(par, root):
    tot = 0
    for c in par:
        p = c
        while p != root: tot += 1; p = par[p]
    return tot

def main(outp):
    res = []
    for W in sorted(glob.glob(f'{D}/s*'), key=lambda w: int(w.split('/s')[-1])):
        s = int(W.split('/s')[-1])
        rows = tsv(f'{W}/in/data_hp.tsv'); tcl = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
        tt = tsv(f'{W}/in/truth_tree.tsv'); tpar = {r['clone']: r['parent'] for r in tt}; tccf = {r['clone']: float(r['true_ccf']) for r in tt}
        troot = [c for c, p in tpar.items() if p == 'root'][0]
        shape_true = 'branch' if len([c for c in tpar if tpar[c] == troot]) > 1 else 'linear'
        # arm a
        arms = {}
        se = pooled_se(rows, tcl)
        cca = {c: (tccf[c], se.get(c, 0.05)) for c in tpar}
        arms['true'] = (tcl, {c: v[0] for c, v in cca.items()}, cca, {c: p for c, p in tpar.items() if p != 'root'})
        # arm b
        bm = tsv(f'{W}/base_h1_map.tsv'); bcl = {r['mutation_id']: r['cluster_id'] for r in bm}
        bccf = {r['cluster_id']: float(r['ccf']) for r in bm}; se = pooled_se(rows, bcl)
        ccb = {c: (bccf[c], se[c]) for c in bccf}
        bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
        for m, c in bcl.items(): bi[c][tcl[m]] += 1; bt[tcl[m]][c] += 1
        im = {c: x.most_common(1)[0][0] for c, x in bi.items()}; tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}
        o2o = len(bi) == len(bt) and len(set(im.values())) == len(bi) and len(set(tm.values())) == len(bt)
        btrue = None
        if o2o:
            inv = {t: c for c, t in im.items()}
            btrue = {inv[t]: inv[p] for t, p in tpar.items() if p != 'root'}
        arms['base'] = (bcl, {c: v[0] for c, v in ccb.items()}, ccb, btrue)
        for arm, (cl, ccf, cc, truepar) in arms.items():
            nodes = list(cc); root = max(cc, key=lambda c: cc[c][0])
            shapes = feasible(cc)
            if truepar is not None and truepar not in shapes and max(ccf, key=ccf.get) == [c for c in nodes if c not in truepar][0]:
                shapes.append(truepar); added = 1
            else: added = 0
            # truth root must be the cluster with the largest CCF for the true shape to be reachable
            in_set = int(truepar is not None and truepar in shapes)
            mb = max(nleaves(p, nodes) for p in shapes)
            br = sorted([p for p in shapes if nleaves(p, nodes) == mb], key=lambda p: depth_sum(p, root))[0]
            br_ok = int(truepar is not None and br == truepar)
            for pnew in (0.4, 1.0):
                for ms in (1, 2, 3):
                    rng = np.random.default_rng(s * 1000 + int(pnew * 10) * 10 + ms)
                    delta = {}
                    for c in sorted(tpar, key=lambda c: -tccf[c]):
                        z = rng.normal(0, SC); u = rng.random()
                        delta[c] = 0.0 if tpar[c] == 'root' else delta[tpar[c]] + (z if u < pnew else 0.0)
                    nt = [c for c in tpar if tpar[c] != 'root']
                    perm = dict(zip(nt, rng.permutation([delta[c] for c in nt]))); perm[troot] = 0.0
                    rng2 = np.random.default_rng(s * 1000 + int(pnew * 10) * 10 + ms + 7)
                    for ctrl, dl in (('meth', delta), ('null_delta', perm)):
                        obs = sim_obs(rows, tcl, tpar, tccf, dl, np.random.default_rng(rng2.integers(1 << 31)))
                        variants = [(ctrl, obs)]
                        if ctrl == 'meth':
                            ks = list(obs); vals = [obs[k] for k in ks]; pi = rng2.permutation(len(ks))
                            variants.append(('null_snv', {ks[i]: vals[pi[i]] for i in range(len(ks))}))
                        for name, ob in variants:
                            nshift = sum(1 for c in nt if dl[c] != dl[tpar[c]])
                            st = cluster_stats(to_d(ob), cl)
                            fits = [('diff', [logml(st, p, root, ccf, nodes) for p in shapes])]
                            for SB in SB_FIT:
                                sa = abs_stats(ob, cl, SB)
                                fits.append((f'abs{SB}', [logml_abs(sa, p, root, ccf, nodes) for p in shapes]))
                            for model, lls in fits:
                                top = shapes[int(np.argmax(lls))]
                                ok = int(truepar is not None and top == truepar)
                                if in_set and len(shapes) > 1:
                                    lt = lls[shapes.index(truepar)]; lbf = lt - max(l for p, l in zip(shapes, lls) if p != truepar)
                                else: lbf = float('nan')
                                res.append(dict(seed=s, true_shape=shape_true, arm=arm, pnew=pnew, mseed=ms, ctrl=name, model=model,
                                                nshapes=len(shapes), in_set=in_set, added=added, o2o=int(truepar is not None), top_ok=ok,
                                                branch_rule_ok=br_ok, lbf=round(lbf, 3), n_shift_edges=nshift))
    keys = list(res[0])
    with open(outp, 'w') as f:
        f.write('\t'.join(keys) + '\n')
        for r in res: f.write('\t'.join(str(r[k]) for k in keys) + '\n')

if __name__ == '__main__':
    main(sys.argv[1])
