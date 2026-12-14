"""P2 (outer 4, candidate 2): rescore with VISIBLE truth: keep SNVs with total alt >= 2; a true clone counts only if it keeps >= KMIN
such SNVs (else its SNVs are dropped from both truth and the inferred map; its children re-attach to its parent). Inferred maps are
restricted to kept SNVs (empty inferred clusters vanish). Scores K right / one-to-one / exact (reference scorer). Majority of seeds 1 4 5.
usage: python3 p2/visible.py <cfg dir> <seed range a-b> arms..."""
import sys, os, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
KMIN = 5
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def wr(p, h, rows):
    with open(p, 'w') as f:
        f.write('\t'.join(h) + '\n'); [f.write('\t'.join(r[k] for k in h) + '\n') for r in rows]
def prep(W):
    V = f'{W}/vis'; os.makedirs(f'{V}/in', exist_ok=True)
    d = tsv(f'{W}/in/data_hp.tsv'); keep = {r['mutation_id'] for r in d if int(r['alt_counts']) >= 2}
    tr = tsv(f'{W}/in/truth.tsv'); n = collections.Counter(r['clone'] for r in tr if r['mutation_id'] in keep)
    alive = {c for c, v in n.items() if v >= KMIN}; keep = {r['mutation_id'] for r in tr if r['mutation_id'] in keep and r['clone'] in alive}
    wr(f'{V}/in/truth.tsv', list(tr[0].keys()), [r for r in tr if r['mutation_id'] in keep])
    tt = tsv(f'{W}/in/truth_tree.tsv'); par = {r['clone']: r['parent'] for r in tt}
    def up(c):
        while c != 'root' and c not in alive: c = par[c]
        return c
    wr(f'{V}/in/truth_tree.tsv', list(tt[0].keys()), [dict(r, parent=up(r['parent'])) for r in tt if r['clone'] in alive])
    for f in ('data_hp.tsv', 'data.tsv'):
        rows = tsv(f'{W}/in/{f}'); wr(f'{V}/in/{f}', list(rows[0].keys()), [r for r in rows if r['mutation_id'] in keep])
    return V, keep, len(tt) - len(alive)
def sc(W, V, keep, a, h):
    src = f'{W}/{a}/h{h}'; d = f'{V}/{a}_h{h}'; os.makedirs(d, exist_ok=True)
    if not os.path.lexists(f'{d}/in'): os.symlink(f'{V}/in', f'{d}/in')
    rows = tsv(f'{src}/map.tsv'); wr(f'{d}/x_map.tsv', list(rows[0].keys()), [r for r in rows if r['mutation_id'] in keep])
    used = {r['clone_id'] for r in rows if r['mutation_id'] in keep}
    # drop inferred clusters that lost all SNVs: re-attach in newick by keeping only used nodes
    sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools'); from eval_diplosim_haploclone import newick_parents
    ip = newick_parents(open(f'{src}/map.nwk').read())
    def upi(c):
        while c not in ('root', None) and c not in used: c = ip.get(c)
        return c or 'root'
    np_ = {c: upi(ip.get(c)) for c in used}
    def nwk(c):
        ch = [x for x in np_ if np_[x] == c]
        return f"({','.join(nwk(x) for x in ch)}){c}" if ch else c
    open(f'{d}/x_map.nwk', 'w').write('(' + ','.join(nwk(c) for c in np_ if np_[c] == 'root') + ')root;\n')
    return S.score(d, 'x')
cfg = sys.argv[1]; a0, a1 = map(int, sys.argv[2].split('-')); arms = sys.argv[3:]
tot = collections.Counter(); relab = 0
for s in range(a0, a1 + 1):
    W = f'{cfg}/s{s}'; V, keep, lost = prep(W); relab += lost > 0
    for a in arms:
        r = [sc(W, V, keep, a, h) for h in (1, 4, 5)]
        for m in ('k', 'o2o', 'exact'): tot[(a, m)] += int(sum(x[m] for x in r) >= 2)
print(cfg.split('/')[-1], f'trees {a1 - a0 + 1}, trees with an invisible clone {relab} |', ' | '.join(f"{a}: k {tot[(a,'k')]} o2o {tot[(a,'o2o')]} exact {tot[(a,'exact')]}" for a in arms))
