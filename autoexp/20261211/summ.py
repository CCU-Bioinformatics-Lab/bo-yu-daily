"""Summarise grid scores: per config x feature, 3- and 5-clone trees apart; adds k_oracle (score_clusters.k_oracle) and
oracle_ok. usage: summ.py <glob of cfg dirs> <features comma> [> tsv]"""
import csv, glob, sys, os, functools
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b'); os.chdir('/bip8_disk/boyu114/main_work')
from score_clusters import k_oracle
@functools.lru_cache(None)
def ko(IN, s):
    try: return k_oracle(IN, s)
    except Exception: return None
print('cfg\tfeat\tn_clones\ttrees\tcount_ok\toracle_ok\ttree_exact\tover\tunder\ttrunk_split\tpure58\tn58\tpure_all\tn_all')
for W in sorted(glob.glob(sys.argv[1])):
    for F in sys.argv[2].split(','):
        f = f'{W}/{F}/score.tsv'
        if not os.path.exists(f): continue
        R = [r for r in csv.DictReader(open(f), delimiter='\t') if r['k_pre'] != 'NA']
        for n in ('3', '5'):
            T = [r for r in R if r['n_clones'] == n]
            s = lambda k: sum(int(r[k]) for r in T)
            oo = 0
            for r in T:
                k = ko(f'{W}/in', int(r['seed']))
                oo += k is not None and int(r['k_pre']) == k and 'cnwgd' not in W
            pa = sum(int(r[f'pure_{b}']) for r in T for b in ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8'])
            na = sum(int(r[f'n_{b}']) for r in T for b in ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8'])
            print('\t'.join(map(str, [os.path.basename(W), F, n, len(T), s('count_ok'), oo if 'cnwgd' not in W else 'NA', s('tree_exact'),
                                      s('over'), s('under'), s('trunk_split'), s('pure_0.5-0.8'), s('n_0.5-0.8'), pa, na])))
