"""Paired score of two (set_dir, arm) on the same seeds (probe sets with 30 trees). K from the truth tree.
usage: python3 cscore.py <dirA> <armA> <dirB> <armB> <seed0> <n>"""
import sys, os, csv
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261214/bin')
from score import score, p2
DA, A, DB, B, S0, N = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
res = {}
for s in range(S0, S0 + N):
    wa, wb = f'{DA}/s{s}', f'{DB}/s{s}'
    if not (os.path.exists(f'{wa}/{A}_map.tsv') and os.path.exists(f'{wb}/{B}_map.tsv')): continue
    K = sum(1 for _ in open(f'{wa}/in/truth_tree.tsv')) - 1
    res[s] = (K, score(wa, A), score(wb, B))
print(f'{os.path.basename(DA)}:{A} vs {os.path.basename(DB)}:{B}  trees {len(res)}/{N}')
for K in (3, 4, 5, 'all'):
    ss = [s for s in res if K == 'all' or res[s][0] == K]; line = f'  K={K} n={len(ss)}'
    for m in ('exact', 'k', 'o2o'):
        a = sum(res[s][1][m] for s in ss); b = sum(res[s][2][m] for s in ss)
        up = sum(res[s][2][m] > res[s][1][m] for s in ss); dn = sum(res[s][2][m] < res[s][1][m] for s in ss)
        line += f' | {m} {a}->{b} ({up}:{dn} p {p2(up, dn):.2g})'
    print(line)
