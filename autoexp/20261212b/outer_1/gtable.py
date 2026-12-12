"""Outer loop 1 / A: group-level structure-exact (gscore, majority over haploclone seeds 1-3) next to the per-SNV exact, for the
existing runs (no reruns). usage: python3 outer_1/gtable.py > outer_1/gtable.txt"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from gscore import gscore
import score as S
from score_arm import L, B
D = '/bip8_disk/boyu114/autoexp_20261212b_data'; R = '/bip8_disk/boyu114/main_work/autoexp/20261212b'
def rd(f): return open(f'{R}/hold/{f}').read().split()
SETS = {
 'tune c20d5 orig: base hpp': (L, B, lambda s, h: ({1: f'/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s{s}', 2: f'{D}/noise/h2/s{s}', 3: f'{D}/noise/h3/s{s}'}[h], 'hpp')),
}
for cfg in ('c20d5', 'c100d5', 'c100d25', 'c100d25c', 'c20d5x100'):
    for arm in ('hp', 'hpp', 'pa', 'ps', 'orp'):
        if os.path.exists(f'{D}/g1/{cfg}/s1/sc_{arm}_h1') or os.path.exists(f'{D}/g1/{cfg}/s1/{arm}/h1/map.nwk'):
            SETS[f'tune {cfg}: {arm}'] = (L, B, lambda s, h, cfg=cfg, arm=arm: (f'{D}/g1/{cfg}/s{s}/sc_{arm}_h{h}', 'x'))
for hd, sfx in (('hold', ''), ('hold2', '2')):
    for arm in ('hpp', 'pa'):
        SETS[f'{hd} c100d25: {arm}'] = (rd(f'lin{sfx}.txt'), rd(f'br{sfx}.txt'), lambda s, h, hd=hd, arm=arm: (f'{D}/{hd}/c100d25/s{s}/sc_{arm}_h{h}', 'x'))
def link(W, arm_dir):
    pass
res = {}
for name, (Ls, Bs, f) in SETS.items():
    g = {}; e = {}; ok = True
    for s in Ls + Bs:
        gs = []; es = []
        for h in (1, 2, 3):
            W, arm = f(s, h)
            if arm == 'x' and not os.path.exists(f'{W}/x_map.nwk'):
                base = W.rsplit('/sc_', 1); a2, hh = base[1].rsplit('_h', 1); O = f'{base[0]}/{a2}/h{hh}'
                if not os.path.exists(f'{O}/map.nwk'): ok = False; break
                os.makedirs(W, exist_ok=True)
                for x, y in (('in', f'{base[0]}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
                    if not os.path.lexists(f'{W}/{x}'): os.symlink(y, f'{W}/{x}')
            gs.append(gscore(W, arm)['gexact']); es.append(S.score(W, arm)['exact'])
        if not ok: break
        g[s] = int(sum(gs) >= 2); e[s] = int(sum(es) >= 2)
    if not ok: print(f'{name:28} incomplete'); continue
    res[name] = g
    print(f'{name:28} exact lin {sum(e[s] for s in Ls):2} br {sum(e[s] for s in Bs):2} all {sum(e.values()):3} | structure-exact lin {sum(g[s] for s in Ls):2} br {sum(g[s] for s in Bs):2} all {sum(g.values()):3} /{len(g)}')
for a, b in (('tune c100d25: pa', 'tune c100d25: hpp'), ('hold c100d25: pa', 'hold c100d25: hpp'), ('hold2 c100d25: pa', 'hold2 c100d25: hpp'), ('tune c20d5x100: hpp', 'tune c20d5: hpp'), ('tune c100d25: hpp', 'tune c20d5: hpp')):
    if a in res and b in res:
        up = sum(res[a][s] > res[b][s] for s in res[a]); dn = sum(res[a][s] < res[b][s] for s in res[a])
        print(f'structure {a} vs {b}: {up}:{dn} p {S.p2(up, dn):.2g}')
