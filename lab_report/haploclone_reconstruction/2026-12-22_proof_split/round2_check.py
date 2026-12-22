"""usage: python3 round2_check.py   (1) are 'loose' answers real? smaller true-clone cluster size, nearest fitted CCF; (2) reads between the two clones: siblings vs parent-child, hg8"""
import csv, os, collections, statistics as st
H = os.path.dirname(os.path.abspath(__file__)); D = '/bip8_disk/boyu114/proof_split_20261222_data'
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
import io, sys, contextlib
sys.argv = ['x', 'test', '', '', '']
with contextlib.redirect_stdout(io.StringIO()): exec(open(H + '/score.py').read())
for S_ in ('test', 'chain'):
    for a in ('joint', 'v2_ba', 'v2_b'):
        sz, junk, n = [], 0, 0
        for x in t(f'{H}/{S_}.tsv'):
            for r in '012':
                W = f"{D}/{S_}/hg8/s{x['seed']}/r{r}"; q = one(W, a, x)
                if not q['loose']: continue
                n += 1; J = [(float(z['ccf']), int(z['n_snvs'])) for z in t(f'{W}/{a}/run.joint_tree.tsv') if z['parent_id'] != 'root']
                if q['right']: sz.append(min(z[1] for z in J))
                else: junk += 1
        print(S_, a, 'shape right', n, '| CCFs also right', len(sz), 'smaller cluster size', sorted(sz), '| shape right but CCF wrong', junk)
print('\nset seed gap | per draw: pairs between the clones, spanning reads 11/10/01 (a = parent or sibling a), proof pairs')
for S_ in ('test', 'chain'):
    tot = collections.Counter()
    for x in t(f'{H}/{S_}.tsv'):
        o = []
        for r in '012':
            W = f"{D}/{S_}/hg8/s{x['seed']}/r{r}"; tr = {q['mutation_id']: q['clone'] for q in t(W + '/in/truth.tsv')}; hp = {q['mutation_id']: q['snv_hp'] for q in t(W + '/in/data_hp.tsv')}
            c = [0, 0, 0, 0]; n = 0
            for q in t(W + '/in/pairs.tsv'):
                i, j = q['mutation_i'], q['mutation_j']
                if {tr.get(i), tr.get(j)} != {x['a'], x['b']} or not hp[i] == hp[j] == q['hap']: continue
                u, v = int(q['n10']), int(q['n01'])
                if tr[i] != x['a']: u, v = v, u
                n += 1; c[0] += int(q['n11']); c[1] += u; c[2] += v
            o.append(f'{n}: {c[0]}/{c[1]}/{c[2]}'); tot.update({'pairs': n, '11': c[0], '10': c[1], '01': c[2]})
        print(S_, x['seed'], f"{abs(float(x['ccf_a']) - float(x['ccf_b'])):.3f}", ' | '.join(o))
    print(S_, 'total', dict(tot))
