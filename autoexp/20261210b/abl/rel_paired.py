"""Paired wrong cluster-pair relations (rel_tot - rel_ok), per N, on seeds present in both cfgs; trees better / worse.
usage: rel_paired.py A B [A2 B2 ...]"""
import csv, sys
D = '/bip8_disk/boyu114/autoexp_20261210b_data/abl'
def L(c): return {r['seed']: r for r in csv.DictReader(open(f'{D}/{c}/score.tsv'), delimiter='\t') if r['k_pre'] != 'NA' and r['rel_tot'] != 'NA'}
a = sys.argv[1:]
for x, y in zip(a[::2], a[1::2]):
    A, B = L(x), L(y); S = set(A) & set(B); out = []
    for cell in ('N3', 'N5'):
        ss = [s for s in S if A[s]['cell'].startswith(cell)]
        w = lambda R: sum(int(R[s]['rel_tot']) - int(R[s]['rel_ok']) for s in ss)
        fr = lambda R: sum(int(R[s]['rel_ok']) / int(R[s]['rel_tot']) for s in ss if int(R[s]['rel_tot'])) / max(1, len(ss))
        bt = sum(int(B[s]['rel_ok']) * int(A[s]['rel_tot']) > int(A[s]['rel_ok']) * int(B[s]['rel_tot']) for s in ss)
        wr = sum(int(B[s]['rel_ok']) * int(A[s]['rel_tot']) < int(A[s]['rel_ok']) * int(B[s]['rel_tot']) for s in ss)
        out.append(f'{cell}: wrong {w(A)}->{w(B)}, mean acc {fr(A):.3f}->{fr(B):.3f}, better/worse {bt}/{wr}')
    print(f'{x} -> {y}: ' + ' | '.join(out))
