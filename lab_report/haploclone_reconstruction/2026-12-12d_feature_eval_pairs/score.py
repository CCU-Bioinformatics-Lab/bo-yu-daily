"""Feature check 2 scoring: hp (check 1) vs hpp (+ read pairs) on the 50 balanced trees. usage: python3 score.py > summary.txt"""
import sys, collections, csv
sys.path.insert(0, '../2026-12-12c_feature_eval_hp')
import score as s1
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
D1 = '/bip8_disk/boyu114/feature_eval_20261212_data/hp'; D2 = '/bip8_disk/boyu114/feature_eval_20261212_data/pairs'
def sc(s, arm):
    return s1.score(f'{D1}/s{s}', 'hp') if arm == 'hp' else s1.score(f'{D2}/s{s}', 'hpp')
cause = {}
for line in open('../2026-12-12c_feature_eval_hp/hp_failures.txt'):
    p = line.rstrip('\n').split('\t')
    if len(p) == 6 and p[0].isdigit(): cause[int(p[0])] = p[3]
res = {s: {a: sc(s, a) for a in ('hp', 'hpp')} for s in L + B}
for grp, ss in (('linear', L), ('branch', B), ('all', L + B)):
    out = []
    for met in ('k', 'o2o', 'exact'):
        a = sum(res[s]['hp'][met] for s in ss); b = sum(res[s]['hpp'][met] for s in ss)
        up = sum(res[s]['hpp'][met] > res[s]['hp'][met] for s in ss); dn = sum(res[s]['hpp'][met] < res[s]['hp'][met] for s in ss)
        out.append(f'{met} hp {a}/{len(ss)} hpp {b}/{len(ss)} ({up}:{dn} p {s1.p2(up, dn):.2g})')
    print(f'[{grp}] ' + ' | '.join(out))
c = collections.Counter(); fixed = collections.Counter()
for s, why in cause.items():
    c[why] += 1; fixed[why] += res[s]['hpp']['exact']
print('check-1 failure groups rescued by pairs (exact):')
for k in c: print(f'  {k}: {fixed[k]}/{c[k]}')
npairs = {s: sum(1 for _ in open(f'{D2}/s{s}/in/pairs.tsv')) - 1 for s in L + B}
print('pairs per tree: median', sorted(npairs.values())[25], 'min', min(npairs.values()), 'max', max(npairs.values()))
