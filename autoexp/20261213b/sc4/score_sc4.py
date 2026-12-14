"""Score SC4 vs baseline (base_h1/h4/h5 majority, >= 2 of 3) and vs sc3, per true K.
usage: python3 score_sc4.py <set_dir> <seeds: a-b> [arm=sc4] [ref=sc3]"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
D, sel = sys.argv[1], sys.argv[2]; arm = sys.argv[3] if len(sys.argv) > 3 else 'sc4'; ref = sys.argv[4] if len(sys.argv) > 4 else 'sc3'
seeds = range(int(sel.split('-')[0]), int(sel.split('-')[1]) + 1)
tot = collections.defaultdict(collections.Counter); rows = []
for s in seeds:
    W = f'{D}/s{s}'
    try: bs = [score(W, f'base_h{h}') for h in (1, 4, 5)]; x = score(W, arm)
    except FileNotFoundError: continue
    try: y = score(W, ref)
    except FileNotFoundError: y = None
    kt = bs[0]['kt']
    for g in (kt, 'all'):
        t = tot[g]; t['n'] += 1
        for met in ('k', 'o2o', 'exact'):
            b = int(sum(q[met] for q in bs) >= 2); c = x[met]; r = y[met] if y else 0
            t[f'b_{met}'] += b; t[f's_{met}'] += c; t[f'r_{met}'] += r
            t[f'wb_{met}'] += c > b; t[f'lb_{met}'] += c < b; t[f'wr_{met}'] += c > r; t[f'lr_{met}'] += c < r
    rows.append(f"s{s} K{kt} base ki{[q['ki'] for q in bs]} ex{[q['exact'] for q in bs]} | {ref} ki {y and y['ki']} ex {y and y['exact']} | {arm} ki {x['ki']} o2o {x['o2o']} ex {x['exact']}")
print('\n'.join(rows))
for g, t in sorted(tot.items(), key=lambda x: str(x[0])):
    print(f"K={g} n={t['n']}: " + ' | '.join(
        f"{m} base {t['b_'+m]} {ref} {t['r_'+m]} {arm} {t['s_'+m]} (vs base {t['wb_'+m]}:{t['lb_'+m]} p {p2(t['wb_'+m], t['lb_'+m]):.2g}; vs {ref} {t['wr_'+m]}:{t['lr_'+m]} p {p2(t['wr_'+m], t['lr_'+m]):.2g})"
        for m in ('k', 'o2o', 'exact')))
