"""A8 summary: estimated PI distribution and over/under-split counts per arm, per K. usage: python3 summ.py <setting> arms..."""
import sys, csv, os, numpy as np
D = '/bip8_disk/boyu114/autoexp_20261214_data/tune/' + sys.argv[1]
seeds = range(3001, 3121); KOF = lambda s: 3 if s < 3041 else 4 if s < 3081 else 5
pis = []
for s in seeds:
    f = f'{D}/s{s}/work/a8_pi.txt'
    if os.path.exists(f): pis.append(float(open(f).readline()))
pis = np.array(pis)
print(f'{sys.argv[1]} PI n={len(pis)} median={np.median(pis):.4f} mean={pis.mean():.4f} q10/q90={np.quantile(pis,.1):.4f}/{np.quantile(pis,.9):.4f} '
      f'#<1e-4={int((pis<1e-4).sum())} #0.0001-0.01={int(((pis>=1e-4)&(pis<0.01)).sum())} #0.01-0.05={int(((pis>=.01)&(pis<.05)).sum())} #>=0.05={int((pis>=.05).sum())}')
for arm in sys.argv[2:]:
    out = {}
    for s in seeds:
        f = f'{D}/s{s}/{arm}_map.tsv'
        if not os.path.exists(f): continue
        k = len({r['clone_id'] for r in csv.DictReader(open(f), delimiter='\t')})
        out.setdefault(KOF(s), []).append(np.sign(k - KOF(s)))
    line = []
    for K in (3, 4, 5):
        v = np.array(out.get(K, [])); line.append(f'K{K} over/under {int((v>0).sum())}/{int((v<0).sum())}')
    v = np.concatenate([np.array(x) for x in out.values()])
    print(f'  {arm:5s} n={len(v)} over={int((v>0).sum())} under={int((v<0).sum())} | ' + ' | '.join(line))
