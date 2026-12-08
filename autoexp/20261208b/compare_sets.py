"""Compare pre-clustering methods per tree set (autoexp 20261208b). Usage: python3 compare_sets.py METHOD=DIRPREFIX ..."""
import sys, collections
sys.path.insert(0, 'autoexp/20261208b')
import score_clusters as S
SETS = [('c5', '/bip8_disk/boyu114/autoexp_20261208_holdout/work5', 201, 220),
        ('h5', '/bip8_disk/boyu114/autoexp_20261208b_data/work5_hold', 401, 440),
        ('a03', '/bip8_disk/boyu114/autoexp_20261208b_data/work5_a03', 501, 540),
        ('c3t', '/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work', 1, 20),
        ('c3h', '/bip8_disk/boyu114/autoexp_20261208_holdout/work', 101, 120)]
methods = dict(a.split('=') for a in sys.argv[1:])
print('set  method  n  count_ok  compat  ==oracle  under  over(vs oracle)  over(vs truth)')
for name, IN, a, b in SETS:
    ko = {s: S.k_oracle(IN, s) for s in range(a, b + 1)}
    for m, pref in methods.items():
        d = pref.replace('{set}', name)
        try:
            rs = {s: S.score(IN, d, s) for s in range(a, b + 1)}
        except Exception as e:
            print(name, m, 'missing', type(e).__name__); continue
        print(name, m, len(rs), sum(r['count_ok'] for r in rs.values()), sum(r['compat_ok'] for r in rs.values()),
              sum(rs[s]['k_pre'] == ko[s] for s in rs), sum(rs[s]['k_pre'] < ko[s] for s in rs),
              sum(rs[s]['k_pre'] > ko[s] for s in rs), sum(rs[s]['k_pre'] > rs[s]['k_true'] for s in rs))
