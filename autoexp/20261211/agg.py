"""Aggregate summ.py output over purities: per CN state x n_clones x feature. usage: agg.py <summ tsv>"""
import csv, sys, collections
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
agg = collections.defaultdict(collections.Counter)
for r in R:
    k = (r['cfg'].split('_')[0], r['n_clones'], r['feat'])
    for c in ['trees', 'count_ok', 'tree_exact', 'over', 'under', 'trunk_split', 'pure58', 'n58', 'pure_all', 'n_all']:
        agg[k][c] += int(r[c])
    agg[k]['oracle_ok'] += int(r['oracle_ok']) if r['oracle_ok'] != 'NA' else 0
print('cn\tn\tfeat\ttrees\tcount\toracle\texact\tover\tunder\ttrunk\tpure58\tpure_all')
for k in sorted(agg):
    a = agg[k]
    print('\t'.join(map(str, [*k, a['trees'], a['count_ok'], a['oracle_ok'], a['tree_exact'], a['over'], a['under'], a['trunk_split'],
                              f"{a['pure58']}/{a['n58']}", f"{a['pure_all']}/{a['n_all']}"])))
