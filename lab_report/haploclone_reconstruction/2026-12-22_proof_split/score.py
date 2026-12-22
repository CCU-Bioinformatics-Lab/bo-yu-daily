"""usage: python3 score.py <set> "<levels>" "<arms>" "<draws>" [--rows]   right = count + rooted shape right AND both siblings' CCFs recovered within 0.05 by two fitted clusters (base has no fitted CCFs); strict = shape right and main clusters differ"""
import collections, os, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261221'); import score_cl as s
S, L, A, R = sys.argv[1], sys.argv[2].split(), sys.argv[3].split(), sys.argv[4].split(); D = '/bip8_disk/boyu114/proof_split_20261222_data'
T = s.tsv(os.path.dirname(os.path.abspath(__file__)) + f'/{S}.tsv')
def one(W, a, x):
    I, O = W + '/in', f'{W}/{a}'
    if not os.path.exists(O + '/tree.nwk'): return None
    tc = {q['mutation_id']: q['clone'] for q in s.tsv(I + '/truth.tsv')}; lab = {q['mutation_id']: q['clone_id'] for q in s.tsv(O + '/map.tsv')}
    seen = collections.Counter(tc[m] for m in lab if tc.get(m, '0') != '0'); ts = [s.truth(I, seen, 5), s.truth(I, seen, 1)]; an = s.answer(O)
    loose = s.shape(an) in {s.shape(q) for q in ts}; c = [collections.Counter(lab[m] for m in lab if tc.get(m) == k) for k in (x['a'], x['b'])]
    ma, mb = [q.most_common(1)[0][0] for q in c]; J = O + '/run.joint_tree.tsv'; fc = [float(q['ccf']) for q in s.tsv(J) if q['parent_id'] != 'root'] if os.path.exists(J) else []
    ccf = any(i != j and abs(u - float(x['ccf_a'])) <= .05 and abs(v - float(x['ccf_b'])) <= .05 for i, u in enumerate(fc) for j, v in enumerate(fc)); return dict(right=loose and ccf, ccf=ccf, k=len(an), loose=loose, split=ma != mb, strict=loose and ma != mb, pure=min(c[0][ma] / sum(c[0].values()), c[1][mb] / sum(c[1].values())))
print('level\tarm\tright\tloose\tCCFs found\tstrict\tK (median)\tmissing')
for l in L:
    for a in A:
        v = [(x['seed'], r, one(f"{D}/{S}/{l}/s{x['seed']}/r{r}", a, x)) for x in T for r in R]; ok = [q[2] for q in v if q[2]]
        if ok: print(l, a, *(f'{sum(q[k] for q in ok)}/{len(ok)}' for k in ('right', 'loose', 'ccf', 'strict')), sorted(q['k'] for q in ok)[len(ok) // 2], len(v) - len(ok), sep='\t')
        if '--rows' in sys.argv: [print('   ', q[0], 'r' + q[1], {k: round(z, 2) if k == 'pure' else z for k, z in q[2].items()} if q[2] else None) for q in v]
