#!/usr/bin/env python3
"""[autoexp 20261210b (C): copy of 20261210 eval_tree_a11.py (attempts 1+11 observation models) + S3p]
S3p = subclone CCF distribution KS stratified by observed N (2, 3, >=4), weighted by real CCF count per stratum;
reported for every dataset with real CCF, next to S3. TRIVIAL_UNIF=1: sim subclone CCF replaced by Uniform(0.2, 0.6) (seeded by tumour id).
 Compare simulated clone trees with real cohorts (PROTOCOL (T)).

usage: eval_tree.py <real_trees_dir> <sim_dir> <out_dir>
sim_dir has sim_edges.tsv / sim_clones.tsv from sim_trees.py run with --offsets; tumor ids '<tid>|+k'.
For each real tumour the simulated tree with the smallest offset whose OBSERVED N equals the real N is used
(closest observed N otherwise; match rate reported).
"""
import csv, os, sys, math, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import obs

MODEL = {  # dataset -> observation model, statistics
    'TRACERx421': ('multiregion', ['S1', 'S2', 'S3', 'S4']),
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

DS_CUR = ['']; TID_CUR = ['']; TARGET_N = [0]
def observe(t, model):
    par, ccf = t['parent'], {k: (v if v is not None else 0.0) for k, v in t['ccf'].items()}
    ns = {k: (v if v is not None else 10**6) for k, v in t['n_snv'].items()}
    cf = {k: (v if v is not None else 0.0) for k, v in t['cf'].items()}
    if model == 'single_cell':
        p, c, n, f = obs.drop_small_cf(par, ccf, ns, cf)
        if DS_CUR[0] == 'Morita2020_AML' and TARGET_N[0]:  # attempt 4: mutation tree (one node per driver)
            import random, zlib
            rng = random.Random(zlib.crc32(TID_CUR[0].encode()))
            import math, os
            LT = float(os.environ.get('A11_LT', '0')); LS = float(os.environ.get('A11_LS', '0'))
            def pois(lam):
                L = math.exp(-lam); k = 0; pr = rng.random()
                while pr > L:
                    k += 1; pr *= rng.random()
                return k
            kids = obs.children(p)
            trunk = [k for k, v in p.items() if v == 'root'][0]
            newp, newc, newn = {}, {}, {}
            def walk(clone, attach):
                k = 1 + pois(LT if clone == trunk else LS)
                last = attach
                for i in range(k):
                    nid = f'{clone}#{i}'; newp[nid] = last; newc[nid] = c[clone]; newn[nid] = 1; last = nid
                for ch in kids.get(clone, []):
                    walk(ch, last)
            walk(trunk, 'root')
            roots = [k for k, v in newp.items() if v == 'root']
            if len(roots) != 1 or not newp:
                return [({'x': 'root'}, {'x': 1.0}, {'x': 1})]
            return [(newp, newc, newn)]
        return [(p, c, n)]
    if model == 'multiregion':  # attempt 1: Frankell 2023 - groups < 5 mutations not clustered; no CCF-gap merge
        p, c, n, _ = obs.contract(par, ccf, ns, gap=-1.0, min_snv=5)
        return [(p, c, n)]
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

def sub_ccfs(ccf_by_clone, trunk_ids, tid=None):
    v = [w for k, w in ccf_by_clone.items() if k not in trunk_ids and w is not None]
    if tid is not None and os.environ.get('TRIVIAL_UNIF') == '1':
        import random, zlib
        rng = random.Random(zlib.crc32(tid.encode()))
        v = [rng.uniform(0.2, 0.6) for _ in v]
    return v

def s3p_stratum(n):
    return '2' if n <= 2 else ('3' if n == 3 else '4+')

def strat_ks(real, sim):
    tot = sum(len(v) for v in real.values()); s = 0.0
    for k, v in real.items():
        d = ks(v, sim.get(k, []))
        s += len(v) / tot * (1.0 if d != d else d)
    return s if tot else float('nan')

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
        DS_CUR[0] = ds
        R = [r for r in tum if r['dataset'] == ds]
        if not R:
            continue
        nend = 2 if model == 'single_sample' else 1
        realS1 = collections.defaultdict(collections.Counter); realS2 = collections.defaultdict(collections.Counter)
        simS1 = [collections.defaultdict(collections.Counter) for _ in range(nend)]
        simS2 = [collections.defaultdict(collections.Counter) for _ in range(nend)]
        rg, sg = [], [[] for _ in range(nend)]; rs, ss = [], [[] for _ in range(nend)]
        rp = collections.defaultdict(list); sp = [collections.defaultdict(list) for _ in range(nend)]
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
                rp[s3p_stratum(len(t['parent']))] += sub_ccfs(t['ccf'], trunk)
            # sim side: pick by observed N
            cands = sorted(sim_by.get(key, []))
            if not cands:
                continue
            tot += 1; best = None
            TARGET_N[0] = n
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
                sp[e][s3p_stratum(len(p))] += sub_ccfs(c, trunk, TID_CUR[0])
        res = {}
        for e in range(nend):
            if 'S1' in stats and realS1: res[('S1', e)] = strat_tvd(realS1, simS1[e])
            if 'S2' in stats and realS2: res[('S2', e)] = strat_tvd(realS2, simS2[e])
            if 'S3' in stats: res[('S3', e)] = ks(rg, sg[e])
            if 'S4' in stats: res[('S4', e)] = ks(rs, ss[e])
            if sum(len(v) for v in rp.values()): res[('S3p', e)] = strat_ks(rp, sp[e])
        for s in stats + ['S3p']:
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
            if ds in g and v == v and s != 'S3p': per_ds[ds].append(v)  # S3p reported separately
        m = [sum(v) / len(v) for v in per_ds.values()]
        return sum(m) / len(m) if m else float('nan'), {k: sum(v) / len(v) for k, v in per_ds.items()}
    mt, pt = mean_group(TUNING); mh, ph = mean_group(HELDOUT)
    with open(os.path.join(out, 'summary.txt'), 'w') as f:
        f.write(f'tuning_mean\t{mt:.4f}\n'); f.write(f'heldout_mean\t{mh:.4f}\n')
        for k, v in {**pt, **ph}.items(): f.write(f'dataset_mean\t{k}\t{v:.4f}\n')
        for ds, t, m in diag: f.write(f'match\t{ds}\t{m}/{t}\n')
        for ds, s, v, per in rows:
            if s in ('S3', 'S3p'): f.write(f'{s}\t{ds}\t{v:.4f}\t{per}\n')
    print(open(os.path.join(out, 'summary.txt')).read())

if __name__ == '__main__':
    main()
