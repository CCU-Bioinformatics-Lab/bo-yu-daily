"""M1: per-SNV filters applied before haploclone (pre-clustering makes the PhyClone outlier model inert, SURPRISES 3).
usage: python3 filt.py IN_DIR OUT_DIR MODE      MODE:
  oracle   drop truth artefacts (upper bound; reads truth.tsv)
  hplr     HP-consistency LR (mainstream): true = alt on one HP, the other HP's alt ~ Bin(alt, eps); artefact = alt split
           Bin(alt, 1/2). pi and eps fitted by EM on all phased-alt SNVs; drop when posterior(artefact) > 1/2.
  hphard   drop when minor-HP alt is significant under mistag: P(Bin(alt, 0.002) >= minor) < 0.001 (frozen rule).
  alt3     total reads only: drop SNVs with < 3 alt reads (frozen rule).
  vafmix   total reads only: EM mixture of artefact component (alt ~ BetaBin over depth, mean m, fitted) vs tumour SNV
           component (alt ~ Bin(depth, VAF) with VAF on a free 20-point grid histogram); drop posterior(artefact) > 1/2.
Writes OUT_DIR/data_hp.tsv, pairs.tsv (pairs of kept SNVs), segments.tsv, truth.tsv, truth_tree.tsv, filt.log."""
import csv, sys, os, math, shutil
from scipy.stats import binom, betabinom
import numpy as np
I, O, MODE = sys.argv[1:4]
os.makedirs(O, exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rows = tsv(f'{I}/data_hp.tsv')
a1 = np.array([int(r['alt_hp1']) for r in rows]); a2 = np.array([int(r['alt_hp2']) for r in rows])
alt = np.array([int(r['alt_counts']) for r in rows]); dep = alt + np.array([int(r['ref_counts']) for r in rows])
mn = np.minimum(a1, a2); ta = a1 + a2
drop = np.zeros(len(rows), bool); info = ''
if MODE == 'oracle':
    art = {r['mutation_id'] for r in tsv(f'{I}/truth.tsv') if r['clone'] == '0'}
    drop = np.array([r['mutation_id'] in art for r in rows])
elif MODE == 'hphard':
    drop = binom.sf(mn - 1, ta, 0.002) < 0.001
elif MODE == 'alt3':
    drop = alt < 3
elif MODE == 'hplr':
    pi, eps = 0.05, 0.005; m = ta > 0
    for _ in range(200):
        lt = 0.5 * (binom.pmf(a2, ta, eps) + binom.pmf(a1, ta, eps)); la = binom.pmf(a1, ta, 0.5)
        post = np.where(m, pi * la / (pi * la + (1 - pi) * lt + 1e-300), 0.0)
        pi = min(max(post[m].mean(), 1e-4), 0.999)
        w = (1 - post) * m; eps = min(max((w * mn).sum() / max((w * ta).sum(), 1), 1e-5), 0.2)
    drop = post > 0.5; info = f'pi {pi:.4f} eps {eps:.5f}'
elif MODE == 'vafmix':
    grid = (np.arange(20) + 0.5) / 20 * 0.6; grid = np.append(grid, [0.75, 0.9, 1.0 - 1e-3])
    w = np.ones(len(grid)) / len(grid); pi, mu, rho = 0.05, 0.1, 0.05
    for _ in range(200):
        lc = binom.pmf(alt[:, None], dep[:, None], grid[None, :]) * w[None, :]; lt = lc.sum(1)
        a_, b_ = mu * (1 / rho - 1), (1 - mu) * (1 / rho - 1); la = betabinom.pmf(alt, dep, a_, b_)
        post = pi * la / (pi * la + (1 - pi) * lt + 1e-300)
        r = lc / (lt[:, None] + 1e-300) * (1 - post)[:, None]; w = r.sum(0) / r.sum(); pi = min(max(post.mean(), 1e-4), 0.5)
        mu = min(max((post * alt).sum() / max((post * dep).sum(), 1), 0.005), 0.3)
    drop = post > 0.5; info = f'pi {pi:.4f} mu {mu:.3f}'
else:
    sys.exit(f'unknown mode {MODE}')
keep = [r for r, d in zip(rows, drop) if not d]; kid = {r['mutation_id'] for r in keep}
with open(f'{O}/data_hp.tsv', 'w', newline='') as f:
    w_ = csv.DictWriter(f, list(rows[0].keys()), delimiter='\t'); w_.writeheader(); w_.writerows(keep)
if os.path.exists(f'{I}/pairs.tsv'):
    pr = tsv(f'{I}/pairs.tsv')
    with open(f'{O}/pairs.tsv', 'w', newline='') as f:
        w_ = csv.DictWriter(f, ['mutation_i', 'mutation_j', 'hap', 'n11', 'n10', 'n01', 'n00'], delimiter='\t'); w_.writeheader()
        w_.writerows([p for p in pr if p['mutation_i'] in kid and p['mutation_j'] in kid])
for fn in ('segments.tsv', 'truth.tsv', 'truth_tree.tsv'):
    shutil.copy(f'{I}/{fn}', f'{O}/{fn}')
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
da = sum(1 for r, d in zip(rows, drop) if d and tc[r['mutation_id']] == '0'); dt = int(drop.sum()) - da
na = sum(1 for r in rows if tc[r['mutation_id']] == '0')
open(f'{O}/filt.log', 'w').write(f'{MODE} dropped {int(drop.sum())}: artefacts {da}/{na}, true {dt} {info}\n')
