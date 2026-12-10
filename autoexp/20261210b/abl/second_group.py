"""Second high pre-cluster (hVAF > 0.85) shape: median hVAF of the 2nd group and its share of all SNVs in groups > 0.85.
usage: second_group.py LOG [LOG...] (haploclone run logs)"""
import re, sys, statistics as st
hv, sh = [], []
for p in sys.argv[1:]:
    t = open(p).read(); m = re.search(r'haplotype VAF \[([^\]]*)\], sizes \[([^\]]*)\]', t)
    if not m: continue
    v = [float(x) for x in m.group(1).split(',')]; n = [int(x) for x in m.group(2).split(',')]
    hi = sorted([(a, b) for a, b in zip(v, n) if a > 0.85], reverse=True)
    if len(hi) >= 2 and hi[1][1] >= 20:
        hv.append(hi[1][0]); sh.append(hi[1][1] / sum(b for a, b in hi))
print(f'n_split={len(hv)}/{len(sys.argv)-1} 2nd_hVAF median={st.median(hv) if hv else float("nan"):.3f} [{min(hv) if hv else 0:.3f},{max(hv) if hv else 0:.3f}] '
      f'share median={st.median(sh) if sh else float("nan"):.3f} [{min(sh) if sh else 0:.3f},{max(sh) if sh else 0:.3f}]')
