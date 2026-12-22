"""Sibling pairs with reads: proof pairs (10>=2, 01>=2, 11=0) and any 10/01, and where the arm put the two SNVs. usage: python3 evidence.py <set> <level> <arm> "<draws>" """
import csv, os, sys
S, L, A, R = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(); D = '/bip8_disk/boyu114/proof_split_20261222_data'
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for x in t(os.path.dirname(os.path.abspath(__file__)) + f'/{S}.tsv'):
    for r in R:
        W = f"{D}/{S}/{L}/s{x['seed']}/r{r}"; tr = {q['mutation_id']: q['clone'] for q in t(W + '/in/truth.tsv')}; hp = {q['mutation_id']: q['snv_hp'] for q in t(W + '/in/data_hp.tsv')}
        z = {q['mutation_id']: q['cluster_id'] for q in t(f'{W}/{A}/run.precluster_joint.tsv')}; n = p = apart = 0; reads = 0
        for q in t(W + '/in/pairs.tsv'):
            i, j = q['mutation_i'], q['mutation_j']
            if {tr[i], tr[j]} != {x['a'], x['b']} or not hp[i] == hp[j] == q['hap']: continue
            a, b, c = int(q['n10']), int(q['n01']), int(q['n11']); n += 1; reads += a + b
            if a >= 2 and b >= 2 and c == 0: p += 1; apart += z.get(i) != z.get(j)
        gap = abs(float(x['ccf_a']) - float(x['ccf_b'])); print(x['seed'], 'r' + r, f'gap {gap:.3f}', f"SNVs {x['n_a']}/{x['n_b']}", 'pairs', n, '10+01 reads', reads, 'proof pairs', p, 'kept apart', apart)
