#!/usr/bin/env python3
"""Promote the 15:39 exploration: PCAWG subclone CCF distribution (by observed N 2 / >=3) under the single-sample
detection-window lens. Histologies split in two halves (sorted names, alternating); pick the window on half A,
test on half B against no window. Seeds 1-3 pooled."""
import sys, importlib.util, collections
D = '/bip8_disk/boyu114/autoexp_20261210_data'; T = '/bip8_disk/boyu114/main_work/autoexp/20261210/tree_eval/'
def load(name):
    spec = importlib.util.spec_from_file_location('m_' + name.replace('.', '_'), T + name); m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, T); spec.loader.exec_module(m); return m
E0 = load('eval_tree_a1.py')
tum = {r['tumor_id']: r for r in E0.read(D + '/real/trees/tumors.tsv') if r['dataset'] == 'PCAWG_CliPP' and r['pass_filter'] == '1'}
hist = sorted({r['cancer_type'] for r in tum.values()})
half = {h: ('A' if i % 2 == 0 else 'B') for i, h in enumerate(hist)}
RT = E0.load_trees(E0.read(D + '/real/trees/edges.tsv'), E0.read(D + '/real/trees/clones.tsv'))
real = collections.defaultdict(list)
for k, t in RT.items():
    if k[0] == 'PCAWG_CliPP' and k[1] in tum:
        n = int(tum[k[1]]['N']); real[(half[tum[k[1]]['cancer_type']], min(n, 3))] += [v for c, v in t['ccf'].items() if c not in t['trunk'] and v is not None]
STS = [E0.load_trees(E0.read(f'{D}/sim/base_s{s}/sim_edges.tsv'), E0.read(f'{D}/sim/base_s{s}/sim_clones.tsv')) for s in (1, 2, 3)]
def score(mod):
    sim = collections.defaultdict(list)
    for ST in STS:
        for (ds, tid), t in ST.items():
            if ds != 'PCAWG_CliPP': continue
            b = tid.rsplit('|+', 1)[0]; p, c, n = mod.observe(t, 'single_sample')[0]; no = len(p)
            if no >= 2: sim[(half[tum[b]['cancer_type']], min(no, 3))] += [v for x, v in c.items() if p[x] != 'root']
    return {h: (E0.ks(real[(h, 2)], sim[(h, 2)]) + E0.ks(real[(h, 3)], sim[(h, 3)])) / 2 for h in 'AB'}
cands = {'none': 'eval_tree_a1.py'}
for fl in ('0.15', '0.2'):
    for dl in ('0.3', '0.4'):
        cands[f'win{fl}_{dl}'] = f'eval_tree_a12_{fl}_{dl}.py'
res = {k: score(load(v)) for k, v in cands.items()}
for k, v in res.items(): print(k, f"A={v['A']:.3f} B={v['B']:.3f}")
best = min((k for k in res if k != 'none'), key=lambda k: res[k]['A'])
print('picked on A:', best, '-> held-out B:', f"{res[best]['B']:.3f}", 'vs none', f"{res['none']['B']:.3f}")
