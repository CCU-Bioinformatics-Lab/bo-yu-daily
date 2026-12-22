"""Fitted cluster CCFs (size) against the truth. usage: python3 ccf.py <set> "<levels>" "<arms>" "<draws>" """
import csv, collections, os, sys
S, L, A, R = sys.argv[1], sys.argv[2].split(), sys.argv[3].split(), sys.argv[4].split(); D = '/bip8_disk/boyu114/proof_split_20261222_data'
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for l in L:
    for x in t(os.path.dirname(os.path.abspath(__file__)) + f'/{S}.tsv'):
        for r in R:
            W = f"{D}/{S}/{l}/s{x['seed']}/r{r}"; print(l, x['seed'], 'r' + r, f"truth {x['ccf_a']}({x['n_a']}) {x['ccf_b']}({x['n_b']})", end=' ')
            for a in A:
                j = [q for q in t(f'{W}/{a}/run.joint_tree.tsv') if q['parent_id'] != 'root']; print('|', a, ' '.join(f"{q['ccf']}({q['n_snvs']})<{q['parent_id']}" for q in j), end=' ')
            print()
