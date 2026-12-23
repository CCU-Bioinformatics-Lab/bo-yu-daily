"""usage: python3 score.py <set> "<levels>" "<conds>" "<arms>" "<draws>" [--rows]
tree = clone count and rooted shape right (truth: clones with >= 5 or >= 1 seen SNVs); right = tree, and every true subclone CCF met within 0.05 by its own fitted cluster
(so that a false cluster cannot make up the count). over / under = more / fewer clusters than true clones."""
import collections, itertools, os, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261221'); import score_cl as s
D = '/bip8_disk/boyu114/autoexp_runs/data/loss_evidence_20261222'; HERE = os.path.dirname(os.path.abspath(__file__))
def one(W, a):
    I, O = W + '/in', f'{W}/{a}'
    if not os.path.exists(O + '/tree.nwk'): return None
    tc = {q['mutation_id']: q['clone'] for q in s.tsv(I + '/truth.tsv')}; used = [q['mutation_id'] for q in s.tsv(O + '/a1.tsv')]
    seen = collections.Counter(tc[m] for m in used if tc[m] != '0'); T = [s.truth(I, seen, 5), s.truth(I, seen, 1)]
    J = s.tsv(O + '/run.joint_tree.tsv'); an = {q['cluster_id']: q['parent_id'] for q in J}; fc = [float(q['ccf']) for q in J if q['parent_id'] != 'root']
    tr = [float(q['true_ccf']) for q in s.tsv(I + '/truth_tree.tsv') if q['parent'] != 'root']
    tree = s.shape(an) in {s.shape(q) for q in T}; ccf = any(all(abs(u - v) <= .05 for u, v in zip(p, tr)) for p in itertools.permutations(fc, len(tr))) if len(fc) >= len(tr) else False
    k = len({len(q) for q in T}) and len(T[0]); return dict(right=tree and ccf, tree=tree, ccf=ccf, over=len(an) > k, under=len(an) < k, k=len(an), fit=[round(x, 3) for x in fc], n=[int(q['n_snvs']) for q in J if q['parent_id'] != 'root'], true=tr)
def table(S, L, C, A, R):
    X = s.tsv(f'{HERE}/{S}.tsv'); return {(l, c, a): {(x['seed'], r): one(f"{D}/{S}/{l}/{c}/s{x['seed']}/r{r}", a) for x in X for r in R} for l in L for c in C for a in A}
if __name__ == '__main__':
    v = table(sys.argv[1], *(q.split() for q in sys.argv[2:6])); print('level\tcond\tarm\tright\ttree\tCCFs found\tover\tunder\tmissing')
    for (l, c, a), t in v.items():
        ok = [q for q in t.values() if q]
        if ok: print(l, c, a, *(f'{sum(q[k] for q in ok)}/{len(ok)}' for k in ('right', 'tree', 'ccf', 'over', 'under')), len(t) - len(ok), sep='\t')
        if '--rows' in sys.argv: [print('   ', *k, 'true', q and q['true'], 'fit', q and q['fit'], 'n', q and q['n'], 'RIGHT' if q and q['right'] else '') for k, q in t.items()]
