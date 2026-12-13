"""Score SC2 vs baseline (majority of base_h1/h4/h5, >=2 of 3) per true K.
usage: python3 score_sc2.py <set_dir> <seeds: a-b or comma list> [sc2 suffix e.g. _e0.026]"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
D, sel = sys.argv[1], sys.argv[2]; suf = sys.argv[3] if len(sys.argv) > 3 else ''
seeds = range(int(sel.split('-')[0]), int(sel.split('-')[1]) + 1) if '-' in sel else sel.split(',')
tot = collections.defaultdict(collections.Counter); rows = []
for s in seeds:
    W = f'{D}/s{s}'
    try:
        bs = [score(W, f'base_h{h}') for h in (1, 4, 5)]; ss = [score(W, f'sc2_base_h{h}{suf}') for h in (1, 4, 5)]
    except FileNotFoundError: continue
    kt = bs[0]['kt']
    for g in (kt, 'all'):
        t = tot[g]; t['n'] += 1
        for met in ('k', 'o2o', 'exact'):
            b = int(sum(x[met] for x in bs) >= 2); c = int(sum(x[met] for x in ss) >= 2)
            t[f'b_{met}'] += b; t[f's_{met}'] += c; t[f'win_{met}'] += c > b; t[f'loss_{met}'] += c < b
    rows.append(f"s{s} K{kt} base ki{[x['ki'] for x in bs]} ex{[x['exact'] for x in bs]} | sc2 ki{[x['ki'] for x in ss]} o2o{[x['o2o'] for x in ss]} ex{[x['exact'] for x in ss]}")
print('\n'.join(rows))
for g, t in sorted(tot.items(), key=lambda x: str(x[0])):
    print(f"K={g} n={t['n']}: " + ' | '.join(f"{m} base {t['b_'+m]} sc2 {t['s_'+m]} ({t['win_'+m]}:{t['loss_'+m]} p {p2(t['win_'+m], t['loss_'+m]):.2g})" for m in ('k', 'o2o', 'exact')))
