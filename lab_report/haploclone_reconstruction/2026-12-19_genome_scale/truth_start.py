"""Is the failure on the close-CCF trees a search failure or missing evidence? Fit K = 2 and K = 3 with the joint model started from the TRUE labels.
T = 2(F3 - F2); the null of T in finished runs has a maximum of about 2-7. usage: python3 truth_start.py <W>"""
import sys, os, csv, collections
W = sys.argv[1]; J = '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads'; s = open(J + '/joint_clean.py').read()
s = s.replace("exec(compile(s, 'm6c_clean', 'exec'))", "exec(compile(s.split(\"if __name__ == '__main__':\")[0], 'm6c_clean', 'exec'))"); exec(compile(s, 'jc', 'exec'))
ids, a, n, pairs = A.load(W); pairs = [p for p in pairs if sum(p[2:]) > 0]
Q = np.array(pairs, float).reshape(-1, 6); st = A.Struct(len(a), Q[:, 0].astype(int), Q[:, 1].astype(int)); d = A.Data(a, n, Q[:, 2:], st)
t = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(W + '/in/truth.tsv'), delimiter='\t')}; tr = list(csv.DictReader(open(W + '/in/truth_tree.tsv'), delimiter='\t'))
tr.sort(key=lambda r: -float(r['true_ccf'])); ix = {r['clone']: i for i, r in enumerate(tr)}; z = np.array([ix[t[m]] for m in ids]); par = [-1 if r['parent'] == 'root' else ix[r['parent']] for r in tr]
f3 = em(d, par, EA, z0=z); f2 = em(d, [-1, 0], EA, z0=np.minimum(z, 1))
print(W[-7:], 'T from truth', round(2 * (f3.F - f2.F), 2), 'K3 ccf', np.round(f3.c, 3), 'w', np.round(f3.w, 3), '| K2', np.round(f2.c, 3), flush=True)
