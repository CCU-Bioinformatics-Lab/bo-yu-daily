"""Summarize ablation cfgs. usage: summ.py cfg [cfg...] -> per cfg: n, count_ok, compat_ok, trunk_split, over, under, tree_exact, rel."""
import csv, sys, collections
D = '/bip8_disk/boyu114/autoexp_20261210b_data/abl'
K = ['count_ok', 'compat_ok', 'trunk_split', 'over', 'under', 'tree_exact']
for c in sys.argv[1:]:
    r = [x for x in csv.DictReader(open(f'{D}/{c}/score.tsv'), delimiter='\t') if x['k_pre'] != 'NA']
    f = lambda k, v: sum(int(x[k]) for x in v if x[k] != 'NA')
    cells = collections.defaultdict(list)
    for x in r: cells[x['cell']].append(x)
    print(c, len(r), ' '.join(f'{k}={f(k, r)}' for k in K), f"rel={f('rel_ok', r)}/{f('rel_tot', r)}",
          '| compat by cell', {k: f('compat_ok', v) for k, v in sorted(cells.items())}, 'split by cell', {k: f('trunk_split', v) for k, v in sorted(cells.items())})
