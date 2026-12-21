"""Joint model's own tree -> map.tsv + tree.nwk for score.py. usage: python3 jt2map.py <run prefix> <O>"""
import csv, sys, collections
P, O = sys.argv[1], sys.argv[2]; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
t = tsv(P + '.joint_tree.tsv'); par = {r['cluster_id']: r['parent_id'] for r in t}
kids = collections.defaultdict(list)
for c, p in par.items(): kids[p].append(c)
nw = lambda c: (('(' + ','.join(nw(k) for k in kids[c]) + ')') if kids[c] else '') + c
open(O + '/tree.nwk', 'w').write('(' + ','.join(nw(k) for k in kids['root']) + ')root;\n')
with open(O + '/map.tsv', 'w') as f:
    f.write('mutation_id\tclone_id\tsample_id\n')
    for r in tsv(P + '.precluster_joint_kept.tsv' if __import__('os').path.exists(P + '.precluster_joint_kept.tsv') else P + '.precluster_joint.tsv'):
        f.write(f"{r['mutation_id']}\t{r['cluster_id']}\t{r['sample_id']}\n")
