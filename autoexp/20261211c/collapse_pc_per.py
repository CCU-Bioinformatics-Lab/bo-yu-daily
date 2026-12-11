# per-tree output copy of outer_3/probe/collapse_pc.py (frozen); prints PER cell seed collapsed_tree_ok (only trees with collapsed one-to-one).
"""Partial-credit scoring: collapse truth clones whose CCF gap < delta (parent-child or siblings), score inferred clusters + MAP tree.
usage: collapse.py '<cell glob>' FEAT delta"""
import csv, glob, sys, collections, re
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def parse_nwk(s):
    s = s.strip().rstrip(';'); par = {}; i = 0
    def node():
        nonlocal i
        ch = []
        if s[i] == '(':
            i += 1
            while True:
                ch.append(node())
                if s[i] == ',': i += 1; continue
                if s[i] == ')': i += 1; break
        j = i
        while i < len(s) and s[i] not in ',()': i += 1
        lab = s[j:i]
        for c in ch: par[c] = lab
        return lab
    node(); return par
def uf(n):
    p = {x: x for x in n}
    def f(x):
        while p[x] != x: x = p[x]
        return x
    return p, f
W, F, d = sys.argv[1], sys.argv[2], float(sys.argv[3])
C = collections.Counter(); rel = collections.Counter(); PER = []
for Wd in sorted(glob.glob(W)):
    for f in sorted(glob.glob(f'{Wd}/{F}/clusters/clusters_s*[0-9].tsv')):
        s = f.split('_s')[-1][:-4]; I = f'{Wd}/in/in{s}'
        tt = tsv(f'{I}/truth_tree.tsv'); ccf = {r['clone']: float(r['true_ccf']) for r in tt}; tp = {r['clone']: r['parent'] for r in tt}
        tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
        p, fnd = uf(list(ccf))
        for a in ccf:
            for b in ccf:
                if a < b:
                    sib = tp[a] == tp[b] and tp[a] != 'root'; pc = tp[a] == b or tp[b] == a
                    if pc and abs(ccf[a] - ccf[b]) < d: p[fnd(a)] = fnd(b)
        col = {c: fnd(c) for c in ccf}
        ncol = len(set(col.values())); C['n'] += 1; C['collapsed_trees'] += ncol < len(ccf)
        cpar = {}
        for c in ccf:
            pa = tp[c]
            while pa != 'root' and col[pa] == col[c]: pa = tp[pa]
            if col[c] != c and pa == 'root' and tp[c]=='root': pass
            if pa != 'root' and col[pa] != col[c]: cpar.setdefault(col[c], set()).add(col[pa])
            elif pa == 'root': cpar.setdefault(col[c], set())
        cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
        def one2one(lab):
            bt = collections.defaultdict(collections.Counter); bc = collections.defaultdict(collections.Counter)
            for m, c in cl.items():
                if m in tc: bt[lab[tc[m]]][c] += 1; bc[c][lab[tc[m]]] += 1
            tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}; cm = {c: x.most_common(1)[0][0] for c, x in bc.items()}
            ok = len(bt) == len(bc) and all(cm[tm[t]] == t for t in bt)
            return ok, cm
        ok0, _ = one2one({c: c for c in ccf}); okc, cm = one2one(col)
        C['strict'] += ok0; C['collapsed_o2o'] += okc
        # tree exact vs collapsed tree
        mp = glob.glob(f'{Wd}/{F}/maps/r_s{s}_map.tsv')
        if okc and mp:
            rows = tsv(mp[0]); c2k = {}
            for r in rows: c2k.setdefault(r['cluster_id'], collections.Counter())[r['clone_id']] += 1
            par = parse_nwk(open(mp[0][:-4] + '.nwk').read())
            k2t = {}
            for c, x in c2k.items():
                if c in cm: k2t[x.most_common(1)[0][0]] = cm[c]
            good = len(set(k2t.values())) == ncol
            for k, t in k2t.items():
                pk = par.get(k)
                while pk is not None and pk not in k2t and pk != 'root': pk = par.get(pk)
                want = cpar.get(t, set())
                got = set() if pk in (None, 'root') else {k2t[pk]}
                if want != got: good = False
            C["collapsed_tree"] += good; PER.append((Wd.split("/")[-1], s, int(good)))
            if ok0: C['strict_and_tree'] += good
print(F, d, dict(C))
for x in PER: print("PER", *x, sep="\t")
