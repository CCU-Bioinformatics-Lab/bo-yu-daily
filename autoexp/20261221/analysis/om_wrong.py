"""oracle_model (true labels, joint model's own tree): clones with a wrong parent. For each: true parent / chosen parent CCFs,
read pairs (same HP, own copy 1) between the clone and its true parent and chosen parent, and pattern sums 11/10/01.
usage: python3 analysis/om_wrong.py"""
import csv, collections
D = '/bip8_disk/boyu114/autoexp_20261221_data'; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
stat = collections.Counter()
for S in ['D1', 'D2', 'D3']:
    for row in tsv(f'sets/{S}.tsv'):
        for r in range(3):
            I = f"{D}/sets/{S}/s{row['seed']}/r{r}/in"; O = f"{D}/runs/oracle_model/{S}/s{row['seed']}/r{r}"
            tp = {x['clone']: x['parent'] for x in tsv(I + '/truth_tree.tsv')}; cc = {x['clone']: float(x['true_ccf']) for x in tsv(I + '/truth_tree.tsv')}
            jt = {x['cluster_id']: x['parent_id'] for x in tsv(O + '/run.joint_tree.tsv')}
            # labels present = clones in answer; truth parent contracted to present clones
            def tpar(c):
                p = tp[c]
                while p != 'root' and p not in jt: p = tp[p]
                return p
            tc = {x['mutation_id']: x['clone'] for x in tsv(I + '/truth.tsv')}
            pc = collections.Counter()
            for p in tsv(I + '/pairs.tsv'):
                a, b = tc.get(p['mutation_i']), tc.get(p['mutation_j'])
                if a and b and a != b: pc[frozenset((a, b))] += int(p['n11']) + int(p['n10']) + int(p['n01'])
            for c, p in jt.items():
                if p == 'root': continue
                t = tpar(c)
                if t == 'root': t = None
                if p != t and t is not None:
                    gtp, gch = cc[t] - cc[c], cc[p] - cc[c]
                    stat['wrong'] += 1
                    stat['chosen=sibling-of-true' if tp.get(p) == tp.get(c) or p in [k for k, v in tp.items() if v == t] else 'other'] += 1
                    stat['chosen parent ccf within .1 of true parent' if abs(cc[p] - cc[t]) < .1 else 'chosen far'] += 1
                    stat['reads to true parent >0' if pc[frozenset((c, t))] else 'reads to true parent 0'] += 1
                    if r == 0: print(S, row['seed'], 'clone', c, f'{cc[c]:.2f}', 'true par', t, f'{cc[t]:.2f}', 'chosen', p, f'{cc[p]:.2f}', 'reads c-true', pc[frozenset((c, t))], 'c-chosen', pc[frozenset((c, p))])
print(dict(stat))
