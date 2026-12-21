"""oracle_model_m1 (true labels, model's own tree) failures: is the chosen tree also sum-rule-valid under the TRUE CCFs (slack 0.02)?
If yes and no cross reads separate them, the topology is ambiguous from CCFs alone. usage: python3 analysis/order_ambig.py"""
import csv, collections
D = '/bip8_disk/boyu114/autoexp_20261221_data'; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
st = collections.Counter()
for S in ['D1', 'D2', 'D3']:
    for row in tsv(f'sets/{S}.tsv'):
        for r in range(3):
            I = f"{D}/sets/{S}/s{row['seed']}/r{r}/in"; O = f"{D}/runs/oracle_model_m1/{S}/s{row['seed']}/r{r}"
            tp = {x['clone']: x['parent'] for x in tsv(I + '/truth_tree.tsv')}; cc = {x['clone']: float(x['true_ccf']) for x in tsv(I + '/truth_tree.tsv')}
            jt = {x['cluster_id']: x['parent_id'] for x in tsv(O + '/run.joint_tree.tsv')}
            def tpar(c):
                p = tp[c]
                while p != 'root' and p not in jt: p = tp[p]
                return p
            truth = {c: tpar(c) for c in jt}
            if truth == jt: st['right'] += 1; continue
            kids = collections.defaultdict(list)
            for c, p in jt.items(): kids[p].append(c)
            ok = all(sum(cc[k] for k in kids[c]) <= cc[c] + 0.02 for c in jt) and len(kids['root']) == 1
            st['wrong, chosen tree valid under true CCF' if ok else 'wrong, chosen tree violates true CCF'] += 1
print(dict(st))
