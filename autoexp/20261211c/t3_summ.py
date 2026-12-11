"""Summary of T3 on true clusters: per cell x mode: trees, mean #constraints, constraints correct, sum-rule unique&true,
constraint-best unique&true, truth kept in best; plus haploclone tree_exact on the same true clusters (TC score.tsv)."""
import csv, sys, collections, os
D = '/bip8_disk/boyu114/autoexp_20261211c_data'
R = [r for f in sys.argv[1:] for r in csv.DictReader(open(f), delimiter='\t')]
g = collections.defaultdict(list)
for r in R: g[(r['cell'], r['mode'])].append(r)
print('cell\tmode\ttrees\tcons/tree\tcons_ok/cons\tsum_unique_true\tbest_unique_true\ttruth_in_best\thaploclone_tree_exact')
for (c, m), v in sorted(g.items()):
    sc = f'{D}/m1/{c}/TC/score.tsv'
    te = sum(r['tree_exact'] == '1' for r in csv.DictReader(open(sc), delimiter='\t')) if os.path.exists(sc) else -1
    n = len(v); nc = sum(int(r['n_cons']) for r in v); nt = sum(max(0, int(r['n_cons_true'])) for r in v)
    print(f"{c}\t{m}\t{n}\t{nc/n:.1f}\t{nt}/{nc}\t{sum(r['topo_sum']=='1' and r['truth_in_sum']=='1' for r in v)}\t"
          f"{sum(r['topo_best']=='1' and r['truth_in_best']=='1' for r in v)}\t{sum(r['truth_in_best']=='1' for r in v)}\t{te}")
