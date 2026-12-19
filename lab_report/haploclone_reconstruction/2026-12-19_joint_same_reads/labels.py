"""SNV labels of the joint model at the K it chose (kpath_joint.tsv, level 1%): refit K = 1, 2, .. without bootstrap, label = argmax posterior.
Writes W/joint_c.tsv (haploclone -c format) and W/joint_tree.txt (the model's own parents; T check against kpath). usage: python3 labels.py <W>"""
import sys, os
W = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)); s = open(H + '/joint_clean.py').read()
s = s.replace("exec(compile(s, 'm6c_clean', 'exec'))", "exec(compile(s.split(\"if __name__ == '__main__':\")[0], 'm6c_clean', 'exec'))")
exec(compile(s, 'jc', 'exec'))
P = [l.rstrip('\n').split('\t') for l in open(W + '/kpath_joint.tsv')]; K = 1
for f in P:
    if float(f[3]) > .01: break
    K = int(f[0]) + 1
ids, a, n, pairs = A.load(W); pairs = [p for p in pairs if sum(p[2:]) > 0]
Q = np.array(pairs, float).reshape(-1, 6); st = A.Struct(len(a), Q[:, 0].astype(int), Q[:, 1].astype(int)); d = A.Data(a, n, Q[:, 2:], st); rng = np.random.default_rng(A.SEED)
f = em(d, [-1], EA, c=[1.0], w=[1.0]); chk = []
while len(f.par) < K:
    g = A.fit_next(d, f, EA, rng); chk.append((len(f.par), round(2 * (g.F - f.F), 2), float(P[len(f.par) - 1][1]))); f = g
z = f.R.argmax(1)
open(W + '/joint_c.tsv', 'w').write('mutation_id\tsample_id\tcluster_id\n' + ''.join(f'{m}\tS1\t{k}\n' for m, k in zip(ids, z)))
open(W + '/joint_tree.txt', 'w').write(f"{K}\t{len(set(z))}\t{','.join(map(str, f.par))}\t{','.join(f'{x:.3f}' for x in f.c)}\t{chk}\n")
