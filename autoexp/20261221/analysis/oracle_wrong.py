"""With true clusters (oracle arm), which clones get a wrong parent, and is it the close pair? usage: python3 analysis/oracle_wrong.py"""
import csv, collections, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools'); from eval_diplosim_haploclone import newick_parents
D = '/bip8_disk/boyu114/autoexp_20261221_data'; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
cnt = collections.Counter()
for S in ['D1', 'D2', 'D3']:
    for row in tsv(f'sets/{S}.tsv'):
        for r in range(3):
            I = f"{D}/sets/{S}/s{row['seed']}/r{r}/in"; O = f"{D}/runs/oracle/{S}/s{row['seed']}/r{r}"
            tp = {x['clone']: x['parent'] for x in tsv(I + '/truth_tree.tsv')}; ccf = {x['clone']: float(x['true_ccf']) for x in tsv(I + '/truth_tree.tsv')}
            m = tsv(O + '/map.tsv'); c2n = collections.Counter((x['cluster_id'], x['clone_id']) for x in m)
            node = {}
            for (c, n), k in c2n.most_common():
                node.setdefault(c, n)
            n2c = collections.defaultdict(set)
            for c, n in node.items(): n2c[n].add(c)
            ip = newick_parents(open(O + '/tree.nwk').read())
            def parent_cl(c):
                n = ip.get(node[c])
                while n is not None and n not in n2c: n = ip.get(n)
                return 'root' if n is None or n == 'root' else min(n2c[n], key=lambda z: -ccf.get(z, 0))
            wrong = [c for c in node if c in tp and parent_cl(c) != tp[c] and len(n2c[node[c]]) == 1]
            merged = [n for n in n2c if len(n2c[n]) > 1]
            a, b = row['pair'].split('/')
            for c in wrong:
                tag = 'pair' if c in (a, b) else 'other'
                true_par_ccf = ccf.get(tp[c], 1.0); gap = true_par_ccf - ccf[c]
                cnt[tag, 'gap<.1' if gap < 0.1 else 'gap>=.1'] += 1
            if merged: cnt['merged_nodes'] += 1
            if not wrong and not merged: cnt['ok_parents'] += 1
print(dict(cnt))
