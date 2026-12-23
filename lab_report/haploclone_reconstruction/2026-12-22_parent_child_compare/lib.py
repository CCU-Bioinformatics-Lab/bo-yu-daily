"""Shared: load the frozen joint model (error-free setting of joint_clean.py) as a module; read a run folder."""
import csv, os, sys, collections
H = os.path.dirname(os.path.abspath(__file__)); J = H + '/../2026-12-19_joint_same_reads'; OLD = '/bip8_disk/boyu114/autoexp_20261218_data/sets'; DATA = '/bip8_disk/boyu114/autoexp_runs/data/parent_child_compare_20261222'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def model():
    s = open(J + '/joint_clean.py').read(); s = s.replace("exec(compile(s, 'm6c_clean', 'exec'))", "exec(compile(s.split(\"if __name__ == '__main__':\")[0], 'm6c_clean', 'exec'))"); g = {'__name__': 'jc'}; exec(compile(s, 'jc', 'exec'), g); return g
def K_of(path):
    K = 1
    for l in open(path):
        f = l.split('\t')
        if float(f[3]) > .01: break
        K = int(f[0]) + 1
    return K
def cross(W, p, c):
    """pairs between parent clone p and child clone c among the SNVs used: (parent snv, child snv, [11, 10, 01, 00]), 10 = parent mutation only"""
    tc = {r['mutation_id']: r['clone'] for r in tsv(W + '/in/truth.tsv')}; A = {r['mutation_id'] for r in tsv(W + '/work/a1.tsv')}; out = []
    for r in tsv(W + '/in/pairs.tsv'):
        i, j = r['mutation_i'], r['mutation_j']; v = [int(r[k]) for k in ('n11', 'n10', 'n01', 'n00')]
        if i not in A or j not in A or {tc[i], tc[j]} != {p, c} or sum(v) == 0: continue
        out.append((i, j, v) if tc[i] == p else (j, i, [v[0], v[2], v[1], v[3]]))
    return out
def cross_raw(W, p, c):
    """like cross(), for folders without work/a1.tsv (every SNV of data_hp.tsv is used)"""
    tc = {r['mutation_id']: r['clone'] for r in tsv(W + '/in/truth.tsv')}; A = {r['mutation_id'] for r in tsv(W + '/in/data_hp.tsv')}; out = []
    for r in tsv(W + '/in/pairs.tsv'):
        i, j = r['mutation_i'], r['mutation_j']; v = [int(r[k]) for k in ('n11', 'n10', 'n01', 'n00')]
        if i in A and j in A and {tc[i], tc[j]} == {p, c} and sum(v): out.append((i, j, v) if tc[i] == p else (j, i, [v[0], v[2], v[1], v[3]]))
    return out
