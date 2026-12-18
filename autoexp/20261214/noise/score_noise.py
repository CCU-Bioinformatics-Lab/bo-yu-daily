"""Score the read-redraw noise run: draws orig (tune/ontsdf), rs1, rs2 (noise/rs1, rs2); arms sc7, a7g; metrics exact, k, compat.
compat copied from bin/score_set.py (that file parses sys.argv on import). usage: python3 score_noise.py"""
import sys, csv, statistics as st
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261214/bin')
from score import score
import feasible_trees as F
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
DR = {'orig': '/bip8_disk/boyu114/autoexp_20261214_data/tune/ontsdf', 'rs1': '/bip8_disk/boyu114/autoexp_20261214_data/noise/rs1',
      'rs2': '/bip8_disk/boyu114/autoexp_20261214_data/noise/rs2'}
ARMS = ('sc7', 'a7g'); M = ('exact', 'k', 'compat'); SEEDS = range(3001, 3121)
KOF = lambda s: 3 if s < 3041 else 4 if s < 3081 else 5
OUT = '/bip8_disk/boyu114/autoexp_20261214_data/noise/scores.tsv'

def compat(W, arm):
    tp = {r['clone']: r['parent'] for r in tsv(f'{W}/in/truth_tree.tsv')}
    troot = [c for c in tp if tp[c] == 'root'][0]; tpar = {c: p for c, p in tp.items() if p != 'root'}
    rows = tsv(f'{W}/{arm}_map.tsv'); cl = f'{W}/work/cl_{arm}.tsv'
    with open(cl, 'w') as f:
        f.write('mutation_id\tcluster_id\n'); [f.write(f"{r['mutation_id']}\t{r['clone_id']}\n") for r in rows]
    cc = F.ccfs(f'{W}/in/data_hp.tsv', cl)
    if len(cc) != len(tp): return 0
    root = max(cc, key=lambda c: cc[c][0])
    return int(F.shape(tpar, troot) in {F.shape(p, root) for p in F.feasible(cc)})

res = {}  # (draw, seed, arm) -> dict
for d, D in DR.items():
    for s in SEEDS:
        for a in ARMS:
            W = f'{D}/s{s}'
            try:
                r = score(W, a); r['compat'] = compat(W, a); res[d, s, a] = r
            except FileNotFoundError:
                pass
ok = [s for s in SEEDS if all((d, s, a) in res for d in DR for a in ARMS)]
print(f'trees complete in all 3 draws x 2 arms: {len(ok)}/120  (missing: {[s for s in SEEDS if s not in ok]})')
with open(OUT, 'w') as f:
    f.write('seed\tK\t' + '\t'.join(f'{d}_{a}_{m}' for d in DR for a in ARMS for m in M) + '\n')
    for s in ok: f.write(f'{s}\t{KOF(s)}\t' + '\t'.join(str(res[d, s, a][m]) for d in DR for a in ARMS for m in M) + '\n')
for K in ('all', 3, 4, 5):
    ss = [s for s in ok if K == 'all' or KOF(s) == K]
    print(f'\n== K={K} n={len(ss)}')
    for m in M:
        tot = {(d, a): sum(res[d, s, a][m] for s in ss) for d in DR for a in ARMS}
        diff = [tot[d, 'a7g'] - tot[d, 'sc7'] for d in DR]
        line = f'  {m:6}'
        for a in ARMS:
            v = [tot[d, a] for d in DR]
            line += f' | {a} ' + '/'.join(map(str, v)) + f' mean {st.mean(v):.1f} sd {st.stdev(v):.1f}'
        line += ' | a7g-sc7 ' + '/'.join(f'{x:+d}' for x in diff) + f' mean {st.mean(diff):+.1f} sd {st.stdev(diff):.1f}'
        print(line)
# per-tree flip rates: a tree "flips" if its 0/1 score is not the same in all 3 draws
print('\nper-tree flips across the 3 draws (trees whose score is not constant), all K:')
for a in ARMS:
    for m in M:
        fl = sum(len({res[d, s, a][m] for d in DR}) > 1 for s in ok)
        pair = [sum(res[x, s, a][m] != res[y, s, a][m] for s in ok) for x, y in (('orig', 'rs1'), ('orig', 'rs2'), ('rs1', 'rs2'))]
        print(f'  {a} {m:6} flipping trees {fl}/{len(ok)} ({fl/len(ok):.0%}); pairwise discordant orig-rs1/orig-rs2/rs1-rs2 {pair}')
for m in M:
    dv = {s: [res[d, s, 'a7g'][m] - res[d, s, 'sc7'][m] for d in DR] for s in ok}
    fl = sum(len(set(v)) > 1 for v in dv.values())
    nz = [sum(v[i] != 0 for v in dv.values()) for i in range(3)]
    print(f'  paired a7g-sc7 {m:6}: trees whose paired difference changes across draws {fl}/{len(ok)}; discordant trees per draw (orig/rs1/rs2) {nz}')
# per-tree mean over draws, to see how much a single draw's total departs from the 3-draw expectation
print('\nwithin-tree binomial view: expected SD of a total from read redraw alone = sqrt(sum p_i(1-p_i)), p_i = per-tree mean over 3 draws')
for a in ARMS:
    for m in M:
        ps = [st.mean(res[d, s, a][m] for d in DR) for s in ok]
        print(f'  {a} {m:6} sqrt(sum p(1-p)) = {sum(p*(1-p) for p in ps)**0.5:.2f}  (x 1.22 for the 3-draw bias of p(1-p): {(1.5*sum(p*(1-p) for p in ps))**0.5:.2f})')
for m in M:
    vs = [st.mean(res[d, s, 'a7g'][m] - res[d, s, 'sc7'][m] for d in DR) for s in ok]
    var = sum(st.pvariance([res[d, s, 'a7g'][m] - res[d, s, 'sc7'][m] for d in DR]) * 1.5 for s in ok)
    print(f'  diff {m:6} read-redraw SD of the paired difference total ~ {var**0.5:.2f}')
