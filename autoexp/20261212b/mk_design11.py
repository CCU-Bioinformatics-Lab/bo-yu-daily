"""1+1 design file = same tree as the feature checks (topology, CCF, SNVs per clone from truth), no CN events. usage: mk_design11.py truth_dir out.design"""
import csv, sys, collections
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
d = sys.argv[1]; tt = tsv(f'{d}/truth_tree.tsv'); n = collections.Counter(r['clone'] for r in tsv(f'{d}/truth.tsv'))
order = []; todo = [r for r in tt if r['parent'] == 'root']
while todo:
    r = todo.pop(0); order.append(r); todo += [x for x in tt if x['parent'] == r['clone']]
name = {r['clone']: f'C{i + 1}' for i, r in enumerate(order)}
with open(sys.argv[2], 'w') as f:
    for r in order:
        f.write(f"clone {name[r['clone']]} {'root' if r['parent'] == 'root' else name[r['parent']]} {float(r['true_ccf'])} {n[r['clone']]}\n")
