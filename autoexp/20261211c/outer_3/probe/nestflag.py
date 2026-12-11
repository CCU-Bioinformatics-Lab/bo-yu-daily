"""Label-free hidden-sibling flag on INFERRED clusters: within-cluster SIB pairs (same HP, HP CN 1, n11=0,n10>=1,n01>=1)
vs null rate from the trunk cluster (highest mean VAF-ish = largest cluster). K_adj = K + flagged. Score count_ok before/after.
usage: sibflag.py '<cell glob>' FEAT"""
import csv, glob, sys, collections
from scipy.stats import binom
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
C = collections.Counter()
for W in sorted(glob.glob(sys.argv[1])):
    for f in sorted(glob.glob(f'{W}/{sys.argv[2]}/clusters/clusters_s*[0-9].tsv')):
        s = f.split('_s')[-1][:-4]; I = f'{W}/in/in{s}'
        tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}; kt = len({r['clone'] for r in tsv(f'{I}/truth_tree.tsv')}); tpar = {r['clone']: r['parent'] for r in tsv(f'{I}/truth_tree.tsv')}
        cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
        d = {r['mutation_id']: r for r in tsv(f'{I}/data_hp.tsv')}
        def cn1(m, hp):
            r = d.get(m); 
            if r is None or r['snv_hp'] != hp: return False
            return r['cn_hp1' if hp == 'HP1' else 'cn_hp2'] == '1'
        n = collections.Counter(); k = collections.Counter()
        for r in tsv(f'{I}/pairs.tsv'):
            a, b = r['mutation_i'], r['mutation_j']
            if a not in cl or b not in cl or cl[a] != cl[b]: continue
            if not (cn1(a, r['hap']) and cn1(b, r['hap'])): continue
            n11, n10, n01 = int(r['n11']), int(r['n10']), int(r['n01'])
            if n11 + n10 + n01 == 0: continue
            n[cl[a]] += 1; k[cl[a]] += (n11 >= 1 and ((n10 >= 2 and n01 == 0) or (n01 >= 2 and n10 == 0)))
        sizes = collections.Counter(cl.values()); trunk = sizes.most_common(1)[0][0]
        e = (k[trunk] + 0.5) / (n[trunk] + 1)
        K = len(sizes); flags = 0; tp = fp = 0
        for c in sizes:
            if c == trunk: continue
            p = binom.sf(k[c] - 1, n[c], e) if n[c] else 1
            fl = k[c] >= 2 and p < 0.01
            # truth: does cluster hold >=2 true clones each >=20% of cluster and siblings?
            comp = collections.Counter(tc[m] for m in cl if cl[m] == c and m in tc)
            multi = sum(v >= 0.2 * sizes[c] for v in comp.values()) >= 2
            tops=[t for t,v in comp.items() if v>=0.2*sizes[c]]
            pcm = multi and any(tpar.get(a)==b for a in tops for b in tops)
            C['pc_clusters'] += pcm; C['tp_pc'] += fl and pcm
            flags += fl; tp += fl and multi; fp += fl and not multi; C['multi_clusters'] += multi
        C['n'] += 1; C['count_ok'] += K == kt; C['count_ok_adj'] += K + flags == kt
        C['flagged'] += flags; C['tp'] += tp; C['fp'] += fp
        C['gain'] += (K + flags == kt) and K != kt; C['loss'] += (K == kt) and (K + flags != kt)
print(sys.argv[1], sys.argv[2], dict(C))
