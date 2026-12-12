"""DUMB baseline (PROTOCOL-style strong control): keep an arm's clusters, rebuild the tree with a fixed rule, no reads:
clusters by pooled own-HP VAF (CCF); highest = trunk; each other cluster (descending CCF) is attached to the lowest-CCF placed cluster that
still has room (parent CCF - sum of its children's CCF >= child CCF - TOL), i.e. prefer branching whenever the sum rule allows it.
usage: python3 dumb.py cfg_dir arm seeds...   (cfg_dir with s*/sc_<arm>_h<seed>/)"""
import sys, os, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
from score_arm import L, B
TOL = 0.05
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def build(W, arm):
    obs = {}
    for r in tsv(f'{W}/in/data_hp.tsv'):
        h = r['snv_hp'].lower()
        if h != 'na': obs[r['mutation_id']] = (int(r[f'alt_{h}']), int(r[f'alt_{h}']) + int(r[f'ref_{h}']))
    a = collections.Counter(); n = collections.Counter(); rows = tsv(f'{W}/{arm}_map.tsv')
    for r in rows:
        if r['mutation_id'] in obs: a[r['clone_id']] += obs[r['mutation_id']][0]; n[r['clone_id']] += obs[r['mutation_id']][1]
    ccf = {c: a[c] / n[c] if n[c] else 0 for c in {r['clone_id'] for r in rows}}
    order = sorted(ccf, key=lambda c: -ccf[c]); par = {order[0]: None}; room = {order[0]: ccf[order[0]]}
    for c in order[1:]:
        cand = [p for p in par if room[p] >= ccf[c] - TOL]
        p = min(cand, key=lambda p: ccf[p]) if cand else order[0]
        # prefer branching: among candidates, the highest-CCF one (siblings under trunk) if room allows
        p = max(cand, key=lambda p: ccf[p]) if cand else order[0]
        par[c] = p; room[p] -= ccf[c]; room[c] = ccf[c]
    def nwk(c):
        ch = [x for x in par if par[x] == c]
        return (f"({','.join(nwk(x) for x in ch)}){c}" if ch else c)
    d = f'{W}/dumb_{arm}'; os.makedirs(d, exist_ok=True)
    for x in ('in',):
        if not os.path.lexists(f'{d}/{x}'): os.symlink(os.path.realpath(f'{W}/in'), f'{d}/{x}')
    open(f'{d}/y_map.nwk', 'w').write(f'({nwk(order[0])})root;\n')
    with open(f'{d}/y_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tcluster_id\tsample_id\tccf\tclonal_prev\n'); [f.write(f"{r['mutation_id']}\t{r['clone_id']}\t{r['clone_id']}\tS1\t{ccf[r['clone_id']]:.4f}\t0\n") for r in rows]
    return S.score(d, 'y')['exact']
cfg, arm = sys.argv[1], sys.argv[2]; seeds = [int(x) for x in sys.argv[3:]]
for name, ss in (('lin', L), ('br', B)):
    v = [int(sum(build(f'{cfg}/s{s}/sc_{arm}_h{h}', 'x') for h in seeds) >= (len(seeds) // 2 + 1)) for s in ss]
    print(cfg.split('/')[-1], arm, 'DUMB(branch-first)', name, sum(v))
