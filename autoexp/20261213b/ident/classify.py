"""Split baseline (majority base_h1/h4/h5) failures by identifiability (RULE.md).
usage: python3 classify.py .../ident/ident.jsonl [L36 L20 L111] > .../ident/split.txt ; also writes per-tree table split_<L>.tsv"""
import sys, json, os, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score
import feasible_trees as F
D = '/bip8_disk/boyu114/autoexp_20261213b_data/hold'; O = '/bip8_disk/boyu114/autoexp_20261213b_data/ident'
ID = {r['seed']: r for r in map(json.loads, open(sys.argv[1]))}
def nfeas(W):  # sum-rule feasible labelled trees given TRUE clustering
    cl = f'{O}/truthcl_{W.split("/")[-1]}.tsv'
    with open(cl, 'w') as f:
        f.write('mutation_id\tcluster_id\n'); [f.write(l.split('\t')[0] + '\t' + l.split('\t')[1] + '\n') for l in list(open(f'{W}/in/truth.tsv'))[1:]]
    n = len(F.feasible(F.ccfs(f'{W}/in/data_hp.tsv', cl))); os.remove(cl); return n
for S in (sys.argv[2:] or ['L36', 'L20', 'L111']):
    rows = []
    for s in sorted(ID):
        W = f'{D}/{S}/s{s}'; b = [score(W, f'base_h{h}') for h in (1, 4, 5)]
        ex = int(sum(x['exact'] for x in b) >= 2); o2o = int(sum(x['o2o'] for x in b) >= 2)
        r = ID[s]; cat = '-' if ex else ('a' if not r['ident'] else 'b' if not o2o else 'c')
        nf = nfeas(W) if cat == 'c' else ''
        rows.append((s, r['K'], r['ident'], ex, o2o, cat, nf, ','.join(r['unident']), ','.join(r['r1']), '/'.join(str(round(c, 3)) for c in r['ccf']), '/'.join(map(str, r['n'])), sorted(x['ki'] for x in b)[1]))
    with open(f'{O}/split_{S}.tsv', 'w') as f:
        f.write('seed\tK\tident\texact\to2o\tcat\tnfeas_truecl\tunident_clones\tr1_clones\ttrue_ccf\tn_snv\tbase_K_median\n')
        [f.write('\t'.join(map(str, x)) + '\n') for x in rows]
    print(f'== {S}')
    for K in (3, 4, 5, 'all'):
        rr = [x for x in rows if K == 'all' or x[1] == K]; idf = [x for x in rr if x[2]]
        c = collections.Counter(x[5] for x in rr); cc = [x for x in rr if x[5] == 'c']
        print(f'  K={K} n={len(rr)} ident {len(idf)} | exact all {sum(x[3] for x in rr)} | exact among ident {sum(x[3] for x in idf)}/{len(idf)} | '
              f'fail {len(rr) - sum(x[3] for x in rr)}: a {c["a"]} b {c["b"]} c {c["c"]} (c with >1 feasible tree {sum(x[6] > 1 for x in cc)}) | exact among unident {sum(x[3] for x in rr if not x[2])}')
