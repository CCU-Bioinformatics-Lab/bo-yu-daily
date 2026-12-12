"""Design file = the same tree as the 1+1 feature checks (topology, CCF, SNVs per clone from truth) plus truncal copy-number
events in CONIPHER's default proportions (gained 0.5, lost 0.3 of positions, all truncal; gain_A / gain_B / gain_both and
loss_B / cnloh_B split evenly). usage: make_design.py truth_dir out.design"""
import csv, sys, collections
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
d = sys.argv[1]; tt = tsv(f'{d}/truth_tree.tsv'); n = collections.Counter(r['clone'] for r in tsv(f'{d}/truth.tsv'))
order = []; todo = [r for r in tt if r['parent'] == 'root']
while todo:
    r = todo.pop(0); order.append(r); todo += [x for x in tt if x['parent'] == r['clone']]
name = {r['clone']: f'C{i + 1}' for i, r in enumerate(order)}
N = sum(n.values()); g = round(0.5 * N); l = round(0.3 * N)
with open(sys.argv[2], 'w') as f:
    for r in order:
        f.write(f"clone {name[r['clone']]} {'root' if r['parent'] == 'root' else name[r['parent']]} {float(r['true_ccf'])} {n[r['clone']]}\n")
    for ev, k in (('loss_B', l // 2), ('cnloh_B', l - l // 2), ('gain_A', g // 3), ('gain_B', g // 3), ('gain_both', g - 2 * (g // 3))):  # losses first: they can only use SNVs not on HP2
        f.write(f'event C1 {ev} {k}\n')
