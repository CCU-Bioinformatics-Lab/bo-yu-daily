"""Per-site alt->ref on truncal SNVs (own HP) in diplosim outputs, same statistic as site_err.py. usage: python3 sim_site_err.py <sim_dir>..."""
import sys, numpy as np
e = []; dd = []
for d in sys.argv[1:]:
    for l in open(f'{d}/diplosim.tsv'):
        f = l.split('\t')
        if f[0] == 'VAR_POS' or float(f[10]) < 0.999: continue
        hp = 1 if f[21] == 'A' else 2
        ref, alt = int(f[22 + 2 * (hp - 1)]), int(f[23 + 2 * (hp - 1)])
        if ref + alt >= 10: e.append(ref / (ref + alt)); dd.append(ref + alt)
e = np.array(e)
print(f'sites {len(e)} median depth {np.median(dd):.0f} mean {e.mean():.4f} | q90 {np.quantile(e,.9):.3f} q95 {np.quantile(e,.95):.3f} q99 {np.quantile(e,.99):.3f} | >0.1 {np.mean(e>0.1):.4f} >0.2 {np.mean(e>0.2):.4f} >0.3 {np.mean(e>0.3):.4f}')
