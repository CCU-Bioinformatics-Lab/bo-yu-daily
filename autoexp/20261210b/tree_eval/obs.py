"""Observation models applied to simulated (and, where stated, real) clone trees.

A tree is (parent: dict child->parent with trunk's parent 'root', ccf: dict, n_snv: dict, cf: dict cell fraction).
"""

def children(parent):
    k = {}
    for c, p in parent.items():
        k.setdefault(p, []).append(c)
    return k

def contract(parent, ccf, n_snv, cf=None, gap=0.1, min_snv=5):
    """Repeatedly merge a non-trunk clone into its parent when CCF gap < gap or n_snv < min_snv."""
    parent, ccf, n_snv = dict(parent), dict(ccf), dict(n_snv)
    cf = dict(cf) if cf else None
    changed = True
    while changed:
        changed = False
        for c in sorted(parent, key=lambda x: ccf[x]):
            p = parent[c]
            if p == 'root':
                continue
            small = min_snv is not None and n_snv.get(c, 10**9) < min_snv
            if (ccf[p] - ccf[c] < gap) or small:
                for k, pp in list(parent.items()):
                    if pp == c:
                        parent[k] = p
                n_snv[p] = n_snv.get(p, 0) + n_snv.get(c, 0)
                if cf is not None:
                    cf[p] = cf.get(p, 0) + cf.get(c, 0); cf.pop(c, None)
                del parent[c]; ccf.pop(c); n_snv.pop(c, None)
                changed = True
                break
    return parent, ccf, n_snv, cf

def drop_small_cf(parent, ccf, n_snv, cf, min_cf=0.01):
    """Single-cell: clones holding < min_cf of cells are merged into their parent."""
    parent, ccf, n_snv, cf = dict(parent), dict(ccf), dict(n_snv), dict(cf)
    changed = True
    while changed:
        changed = False
        for c in sorted(parent, key=lambda x: cf.get(x, 0)):
            p = parent[c]
            if p == 'root' or cf.get(c, 0) >= min_cf:
                continue
            for k, pp in list(parent.items()):
                if pp == c:
                    parent[k] = p
            cf[p] = cf.get(p, 0) + cf.get(c, 0); n_snv[p] = n_snv.get(p, 0) + n_snv.get(c, 0)
            del parent[c]; ccf.pop(c); cf.pop(c, None); n_snv.pop(c, None)
            changed = True
            break
    return parent, ccf, n_snv, cf

def most_branched(parent, ccf):
    """Most-branched sum-rule-compatible tree for one sample (PROTOCOL addendum 1)."""
    trunk = [c for c, p in parent.items() if p == 'root'][0]
    order = sorted([c for c in parent if c != trunk], key=lambda x: -ccf[x])
    newp = {trunk: 'root'}
    depth = {trunk: 0}
    used = {trunk: 0.0}
    for c in order:
        best = None
        for n in newp:
            cap = ccf[n] - used[n]
            if cap + 1e-9 >= ccf[c]:
                key = (depth[n], -cap)
                if best is None or key < best[0]:
                    best = (key, n)
        n = best[1] if best else max(newp, key=lambda x: ccf[x] - used[x])
        newp[c] = n; depth[c] = depth[n] + 1; used[n] += ccf[c]; used[c] = 0.0
    return newp

def shape(parent):
    """N, max depth (trunk = 0), n_leaves, polytomy, Raynaud tree score, r."""
    k = children(parent)
    trunk = [c for c, p in parent.items() if p == 'root'][0]
    depth = {trunk: 0}
    stack = [trunk]
    while stack:
        u = stack.pop()
        for v in k.get(u, []):
            depth[v] = depth[u] + 1; stack.append(v)
    n = len(parent)
    leaves = [c for c in parent if c not in k]
    md = max(depth.values())
    poly = any(len(v) >= 3 for p, v in k.items() if p != 'root')
    if n <= 1:
        return n, 0, 1, False, float('nan'), float('nan')
    ts = 1 - (sum(depth[l] for l in leaves) / len(leaves)) / (n - 1)
    smax = 1 - 1 / (n - 1) if n > 2 else 0.0
    r = ts / smax if smax > 0 else 0.0
    return n, md, len(leaves), poly, ts, r
