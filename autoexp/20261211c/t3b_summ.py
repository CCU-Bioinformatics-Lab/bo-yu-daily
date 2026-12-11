"""T3 v2 summary: per cell x mode: constraints ok, sum-unique-true, best-unique-true, haploclone MAP correct (hc_ok),
combined rule correct (comb_ok). usage: t3b_summ.py FILE [FILE...]"""
import csv, sys, collections
R = [r for f in sys.argv[1:] for r in csv.DictReader(open(f), delimiter='\t')]
g = collections.defaultdict(list)
for r in R: g[(r['cell'], r['feat'], r['mode'])].append(r)
print('cell\tfeat\tmode\ttrees\to2o\tcons_ok/cons\tsum_uniq_true\tbest_uniq_true\thaploclone_ok\tcombined_ok')
for (c, f, m), v in sorted(g.items()):
    o = [r for r in v if r['one2one'] == '1']
    nc = sum(int(r['n_cons']) for r in o); nt = sum(max(0, int(r['n_cons_true'])) for r in o)
    print(f"{c}\t{f}\t{m}\t{len(v)}\t{len(o)}\t{nt}/{nc}\t{sum(r['topo_sum']=='1' and r['truth_in_sum']=='1' for r in o)}\t"
          f"{sum(r['topo_best']=='1' and r['truth_in_best']=='1' for r in o)}\t{sum(r['hc_ok']=='1' for r in o)}\t{sum(r['comb_ok']=='1' for r in o)}")
