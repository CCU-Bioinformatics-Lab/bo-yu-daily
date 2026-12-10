#!/usr/bin/env python3
"""[attempt 1 variant: multiregion observation model] Compare simulated clone trees with real cohorts (PROTOCOL (T)).

usage: eval_tree.py <real_trees_dir> <sim_dir> <out_dir>
sim_dir has sim_edges.tsv / sim_clones.tsv from sim_trees.py run with --offsets; tumor ids '<tid>|+k'.
For each real tumour the simulated tree with the smallest offset whose OBSERVED N equals the real N is used
(closest observed N otherwise; match rate reported).
"""
import csv, os, sys, math, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import obs

MODEL = {  # dataset -> observation model, statistics
    'TRACERx421': ('multiregion', ['S1', 'S2', 'S4']),
    'Morita2020_AML': ('single_cell', ['S1', 'S2']),
    'Miles2020_myeloid': ('single_cell', ['S1', 'S2']),
    'TCGA_Raynaud2018': ('single_sample', ['S1']),
    'PCAWG_CliPP': ('single_sample', ['S3', 'S4']),
}
TUNING = ['TRACERx421', 'Morita2020_AML', 'PCAWG_CliPP']
HELDOUT = ['TCGA_Raynaud2018', 'Miles2020_myeloid']

def stratum(n):
    return str(n) if n < 6 else '6+'

def cls(r, n):
    if n == 3:
        return 'linear' if r < 0.5 else 'star'
    return 'linear' if r < 0.25 else ('star' if r > 0.75 else 'mixed')

def tvd(a, b):
    ka = set(a) | set(b); sa = sum(a.values()) or 1; sb = sum(b.values()) or 1
    return 0.5 * sum(abs(a.get(k, 0) / sa - b.get(k, 0) / sb) for k in ka)

def strat_tvd(real, sim):
    """real/sim: dict stratum -> Counter; weighted by real stratum size."""
    tot = sum(sum(c.values()) for c in real.values()); s = 0.0
    for k, c in real.items():
        if k in sim and sum(sim[k].values()) > 0:
            s += sum(c.values()) / tot * tvd(c, sim[k])
        else:
            s += sum(c.values()) / tot * 1.0
    return s

def ks(x, y):
    if not x or not y:
        return float('nan')
    x, y = sorted(x), sorted(y); i = j = 0; d = 0.0
    while i < len(x) and j < len(y):
        v = min(x[i], y[j])
        while i < len(x) and x[i] <= v: i += 1
        while j < len(y) and y[j] <= v: j += 1
        d = max(d, abs(i / len(x) - j / len(y)))
    return d

def read(path):
    return list(csv.DictReader(open(path), delimiter='\t'))

def load_trees(edges, clones):
    T = collections.defaultdict(lambda: {'parent': {}, 'ccf': {}, 'n_snv': {}, 'cf': {}, 'trunk': set()})
    for e in edges:
        T[(e['dataset'], e['tumor_id'])]['parent'][e['child']] = e['parent']
    for c in clones:
        t = T[(c['dataset'], c['tumor_id'])]
        f = lambda k: float(c[k]) if c.get(k) not in (None, '', 'NA', 'nan') else None
        if c.get('is_trunk') in ('1', 'True', 'TRUE'): t['trunk'].add(c['clone_id'])
        t['ccf'][c['clone_id']] = f('ccf'); t['n_snv'][c['clone_id']] = f('n_snv'); t['cf'][c['clone_id']] = f('cell_fraction')
    return T

import csv as _csv, collections as _col
REGIONS = {}
for _r in _csv.DictReader(open('/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/derived_tsv/cluster_ccf_region.tsv'), delimiter='\t'):
    REGIONS.setdefault(_r['tumour_id'], set()).add(_r['region'])
REGIONS = {k: len(v) for k, v in REGIONS.items()}
CONC = float(os.environ.get('A6_C', '5')); TAU = 0.1
TID_CUR = ['']; TUM_CUR = ['']; RCCF = []
def most_branched_multi(parent, rccf):
    trunk = [x for x, v in parent.items() if v == 'root'][0]
    nodes = list(parent)
    # region CCF of an observed clone = its own truth subtree CCF in that region (merged clones' cells stay in ancestors)
    pat = {x: frozenset(i for i, r in enumerate(rccf) if r.get(x, 0) >= TAU) for x in nodes}
    order = sorted([x for x in nodes if x != trunk], key=lambda x: -sum(r.get(x, 0) for r in rccf))
    newp = {trunk: 'root'}; depth = {trunk: 0}; used = {trunk: [0.0] * len(rccf)}
    for x in order:
        best = None
        for m in newp:
            if not pat[x] <= pat[m] and m != trunk: continue
            caps = [rccf[i].get(m, 0) - used[m][i] for i in range(len(rccf))]
            if all(caps[i] + 1e-9 >= rccf[i].get(x, 0) for i in range(len(rccf))):
                key = (depth[m], -sum(caps))
                if best is None or key < best[0]: best = (key, m)
        m = best[1] if best else parent.get(x) if parent.get(x) in newp else trunk
        newp[x] = m; depth[x] = depth[m] + 1; used[x] = [0.0] * len(rccf)
        for i in range(len(rccf)): used[m][i] += rccf[i].get(x, 0)
    return newp
def observe(t, model):
    par, ccf = t['parent'], {k: (v if v is not None else 0.0) for k, v in t['ccf'].items()}
    ns = {k: (v if v is not None else 10**6) for k, v in t['n_snv'].items()}
    cf = {k: (v if v is not None else 0.0) for k, v in t['cf'].items()}
    if model == 'single_cell':
        p, c, n, f = obs.drop_small_cf(par, ccf, ns, cf)
        return [(p, c, n)]
    if model == 'multiregion':  # attempt 6: k regions, Dirichlet(c * global proportions), detect if region CCF >= TAU
        import random, zlib
        rng = random.Random(zlib.crc32(TID_CUR[0].encode()))
        k = REGIONS.get(TUM_CUR[0], 2)
        cls_ = list(par)
        glob = [max(cf.get(x, 0.0), 1e-6) for x in cls_]
        kids = obs.children(par)
        det = {x: False for x in cls_}
        RCCF.clear()
        for _ in range(k):
            w = [rng.gammavariate(CONC * g, 1.0) for g in glob]; s = sum(w) or 1.0
            prop = {x: w[i] / s for i, x in enumerate(cls_)}
            def sub(x):
                return prop[x] + sum(sub(y) for y in kids.get(x, []))
            rc = {x: sub(x) for x in cls_}
            RCCF.append(rc)
            for x in cls_:
                if rc[x] >= TAU: det[x] = True
        p, c, n = dict(par), dict(ccf), dict(ns)
        for x in sorted(cls_, key=lambda y: c[y]):
            if det[x] or p.get(x) == 'root' or x not in p: continue
            par0 = p[x]
            for kk, pp in list(p.items()):
                if pp == x: p[kk] = par0
            n[par0] = n.get(par0, 0) + n.get(x, 0); del p[x]; c.pop(x); n.pop(x, None)
        p, c, n, _ = obs.contract(p, c, n, gap=-1.0, min_snv=5)
        return [(p, c, n), (most_branched_multi(p, RCCF), c, n)]
    p, c, n, _ = obs.contract(par, ccf, ns)
    if model == 'single_sample':
        return [(p, c, n), (obs.most_branched(p, c), c, n)]
    return [(p, c, n)]

def gaps(ccf_by_clone, trunk_ids):
    out = []
    items = list(ccf_by_clone.items())
    for k, v in items:
        if k in trunk_ids or v is None:
            continue
        o = [w for kk, w in items if kk != k and w is not None]
        if o:
            out.append(min(abs(v - w) for w in o))
    return out

def shares(ns, trunk_ids):
    sub = {k: v for k, v in ns.items() if k not in trunk_ids and v is not None}
    s = sum(sub.values())
    return [v / s for v in sub.values()] if s > 0 else []

def main():
    real_dir, sim_dir, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    tum = [r for r in read(os.path.join(real_dir, 'tumors.tsv')) if r['pass_filter'] == '1']
    RT = load_trees(read(os.path.join(real_dir, 'edges.tsv')), read(os.path.join(real_dir, 'clones.tsv')))
    ST = load_trees(read(os.path.join(sim_dir, 'sim_edges.tsv')), read(os.path.join(sim_dir, 'sim_clones.tsv')))
    sim_by = collections.defaultdict(list)
    for (ds, tid) in ST:
        base, off = tid.rsplit('|+', 1)
        sim_by[(ds, base)].append((int(off), tid))
    rows = []; diag = []
    for ds, (model, stats) in MODEL.items():
        R = [r for r in tum if r['dataset'] == ds]
        if not R:
            continue
        nend = 2 if model in ('single_sample', 'multiregion') else 1
        realS1 = collections.defaultdict(collections.Counter); realS2 = collections.defaultdict(collections.Counter)
        simS1 = [collections.defaultdict(collections.Counter) for _ in range(nend)]
        simS2 = [collections.defaultdict(collections.Counter) for _ in range(nend)]
        rg, sg = [], [[] for _ in range(nend)]; rs, ss = [], [[] for _ in range(nend)]
        matched = tot = 0
        for r in R:
            n = int(r['N'])
            # real side
            key = (ds, r['tumor_id'])
            if n >= 3:
                if r['r'] not in ('', 'NA', 'nan'):
                    realS1[stratum(n)][cls(float(r['r']), n)] += 1
                if r['max_depth'] not in ('', 'NA', 'nan'):
                    realS2[stratum(n)][int(float(r['max_depth']))] += 1
            if key in RT:
                t = RT[key]; trunk = t['trunk'] or {c for c, p in t['parent'].items() if p == 'root'}
                if 'S3' in stats: rg += gaps(t['ccf'], trunk)
                if 'S4' in stats: rs += shares(t['n_snv'], trunk)
            # sim side: pick by observed N
            cands = sorted(sim_by.get(key, []))
            if not cands:
                continue
            tot += 1; best = None
            TUM_CUR[0] = r['tumor_id']
            for off, tid in cands:
                TID_CUR[0] = tid
                o = observe(ST[(ds, tid)], model)
                no = len(o[0][0])
                d = abs(no - n)
                if best is None or d < best[0]:
                    best = (d, o)
                if d == 0:
                    break
            matched += best[0] == 0
            for e, (p, c, ns) in enumerate(best[1]):
                N, md, nl, poly, ts, rr = obs.shape(p)
                if N >= 3:
                    simS1[e][stratum(N)][cls(rr, N)] += 1
                    simS2[e][stratum(N)][md] += 1
                trunk = {k for k, v in p.items() if v == 'root'}
                if 'S3' in stats: sg[e] += gaps(c, trunk)
                if 'S4' in stats: ss[e] += shares(ns, trunk)
        res = {}
        for e in range(nend):
            if 'S1' in stats and realS1: res[('S1', e)] = strat_tvd(realS1, simS1[e])
            if 'S2' in stats and realS2: res[('S2', e)] = strat_tvd(realS2, simS2[e])
            if 'S3' in stats: res[('S3', e)] = ks(rg, sg[e])
            if 'S4' in stats: res[('S4', e)] = ks(rs, ss[e])
        for s in stats:
            vals = [res[(s, e)] for e in range(nend) if (s, e) in res]
            if not vals:
                continue
            rows.append((ds, s, min(vals), ';'.join(f'{v:.4f}' for v in vals)))
        diag.append((ds, tot, matched))
        # per-stratum detail for S1
        with open(os.path.join(out, f'detail_{ds}.tsv'), 'w') as f:
            f.write('stat\tend\tstratum\tside\tcategory\tcount\n')
            for k, c in realS1.items():
                for cat, v in c.items(): f.write(f'S1\treal\t{k}\treal\t{cat}\t{v}\n')
            for e in range(nend):
                for k, c in simS1[e].items():
                    for cat, v in c.items(): f.write(f'S1\t{e}\t{k}\tsim\t{cat}\t{v}\n')
            for k, c in realS2.items():
                for cat, v in c.items(): f.write(f'S2\treal\t{k}\treal\t{cat}\t{v}\n')
            for e in range(nend):
                for k, c in simS2[e].items():
                    for cat, v in c.items(): f.write(f'S2\t{e}\t{k}\tsim\t{cat}\t{v}\n')
    with open(os.path.join(out, 'score_tree.tsv'), 'w') as f:
        f.write('dataset\tgroup\tstat\tdistance\tper_endpoint\n')
        for ds, s, v, per in rows:
            g = 'tuning' if ds in TUNING else 'heldout'
            f.write(f'{ds}\t{g}\t{s}\t{v:.4f}\t{per}\n')
    def mean_group(g):
        per_ds = collections.defaultdict(list)
        for ds, s, v, _ in rows:
            if ds in g and v == v: per_ds[ds].append(v)
        m = [sum(v) / len(v) for v in per_ds.values()]
        return sum(m) / len(m) if m else float('nan'), {k: sum(v) / len(v) for k, v in per_ds.items()}
    mt, pt = mean_group(TUNING); mh, ph = mean_group(HELDOUT)
    with open(os.path.join(out, 'summary.txt'), 'w') as f:
        f.write(f'tuning_mean\t{mt:.4f}\n'); f.write(f'heldout_mean\t{mh:.4f}\n')
        for k, v in {**pt, **ph}.items(): f.write(f'dataset_mean\t{k}\t{v:.4f}\n')
        for ds, t, m in diag: f.write(f'match\t{ds}\t{m}/{t}\n')
    print(open(os.path.join(out, 'summary.txt')).read())

if __name__ == '__main__':
    main()
