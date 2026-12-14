#!/usr/bin/env python3
"""Summarise m1_oracle.py output. Per tree: majority over 3 methylation seeds (>=2 of 3 top shape = true).
usage: summarize.py res.tsv [diff|abs0.05|abs0.15] > summary.txt"""
import csv, sys, collections, numpy as np
from math import comb
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
HARD = {5, 22, 26, 35, 36, 45, 63, 77}
def p2(b, c):
    n = b + c; k = min(b, c); return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
g = collections.defaultdict(list)
MODEL = sys.argv[2] if len(sys.argv) > 2 else 'diff'
print('model', MODEL)
for r in R:
    if r['model'] == MODEL: g[(r['arm'], r['pnew'], r['ctrl'], int(r['seed']))].append(r)
for arm in ('true', 'base'):
    trees = sorted({k[3] for k in g if k[0] == arm})
    one = {s: g[(arm, '0.4', 'meth', s)][0] for s in trees}
    br = {s: int(one[s]['branch_rule_ok']) for s in trees}
    print(f'== arm {arm}: trees {len(trees)}; true shape reachable (o2o & in compatible set) {sum(int(one[s]["in_set"]) for s in trees)}/{len(trees)}; '
          f'#compatible shapes {collections.Counter(int(one[s]["nshapes"]) for s in trees)}; true added outside 2SE set {sum(int(one[s]["added"]) for s in trees)}')
    print(f'  branch rule: all {sum(br.values())}/{len(trees)}  linear {sum(br[s] for s in trees if one[s]["true_shape"]=="linear")}/25  '
          f'branch {sum(br[s] for s in trees if one[s]["true_shape"]=="branch")}/25  hard8 {sum(br[s] for s in HARD)}/8')
    for pnew in ('0.4', '1.0'):
        for ctrl in ('meth', 'null_delta', 'null_snv'):
            maj = {s: int(sum(int(x['top_ok']) for x in g[(arm, pnew, ctrl, s)]) >= 2) for s in trees}
            per = [sum(int(x['top_ok']) for s in trees for x in g[(arm, pnew, ctrl, s)] if x['mseed'] == str(m)) for m in (1, 2, 3)]
            b = sum(maj[s] > br[s] for s in trees); c = sum(maj[s] < br[s] for s in trees)
            lin = sum(maj[s] for s in trees if one[s]['true_shape'] == 'linear'); bra = sum(maj[s] for s in trees if one[s]['true_shape'] == 'branch')
            print(f'  PNEW {pnew} {ctrl:10} maj {sum(maj.values())}/{len(trees)} (lin {lin}/25, br {bra}/25, hard8 {sum(maj[s] for s in HARD)}/8)'
                  f'  per-seed {per}  vs branch rule {b}:{c} p {p2(b, c):.2g}')
            if ctrl == 'meth':
                lb = [float(x['lbf']) for s in trees for x in g[(arm, pnew, ctrl, s)] if x['lbf'] != 'nan']
                lh = [float(x['lbf']) for s in HARD for x in g[(arm, pnew, ctrl, s)] if x['lbf'] != 'nan']
                q = lambda v: ' '.join(f'{x:.1f}' for x in np.percentile(v, [10, 25, 50, 75, 90])) if v else '-'
                print(f'      logBF true-vs-best-wrong (tree x seed) all n={len(lb)} q10/25/50/75/90 [{q(lb)}]  >0: {sum(x>0 for x in lb)}  |.|<1: {sum(abs(x)<1 for x in lb)}')
                print(f'      hard8 n={len(lh)} [{q(lh)}]  >0: {sum(x>0 for x in lh)}')
                if arm == 'true':
                    # by number of shifted edges (seed-level)
                    bs = collections.defaultdict(lambda: [0, 0])
                    for s in trees:
                        for x in g[(arm, pnew, ctrl, s)]:
                            k = (x['true_shape'], x['n_shift_edges']); bs[k][0] += int(x['top_ok']); bs[k][1] += 1
                    print('      seed-level right by (true shape, #shifted edges): ' + '  '.join(f'{k[0]}/{k[1]}: {v[0]}/{v[1]}' for k, v in sorted(bs.items())))
    print('  hard8 per tree (PNEW0.4 meth seeds ok, logBF; PNEW1.0):', ' '.join(
        f's{s}:' + ''.join(x['top_ok'] for x in g[(arm, '0.4', 'meth', s)]) + '/' + ''.join(x['top_ok'] for x in g[(arm, '1.0', 'meth', s)]) for s in sorted(HARD)))
