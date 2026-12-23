"""Does the SNV-number effect remain once the number of 10 reads is fixed? And where do the 10 reads come from. usage: python3 strat.py > strat.txt"""
import ast
from scipy.stats import chi2, fisher_exact
R = [ast.literal_eval(l) for l in open('factorial.txt') if l.startswith("{'cell'")]; big = lambda r: r['cell'].endswith('_n4'); num = den = 0
for t, g in (('0', lambda r: r['ten'] == 0), ('1', lambda r: r['ten'] == 1), ('>=2', lambda r: r['ten'] >= 2)):
    a, b = [r for r in R if g(r) and big(r)], [r for r in R if g(r) and not big(r)]; x, y = sum(r['K'] == 3 for r in a), sum(r['K'] == 3 for r in b); n = len(a) + len(b); m = x + y
    num += x - len(a) * m / n; den += len(a) * len(b) * m * (n - m) / (n * n * (n - 1)); print(f'10 reads {t}: SNV numbers of tree 4 {x}/{len(a)}, of tree 28 {y}/{len(b)}, Fisher p {fisher_exact([[x, len(a) - x], [y, len(b) - y]])[1]:.2g}')
print(f'Mantel-Haenszel over the three strata: chi2 {num * num / den:.2f} p {chi2.sf(num * num / den, 1):.2g}')
g = dict(ccf4=.0912, ccf28=.0804); N = dict(n4=91 * 409, n28=484 * 16)
for c in ('ccf4_n4', 'ccf4_n28', 'ccf28_n4', 'ccf28_n28'):
    v = [r for r in R if r['cell'] == c]; a, b = c.split('_'); pr, sp, te = [sum(r[k] for r in v) / len(v) for k in ('pairs', 'span', 'ten')]
    print(f'{c}: parent x child SNVs {N[b]}; mean pairs {pr:.2f} ({1e5 * pr / N[b]:.1f} per 100,000 combinations); spanning reads per pair {sp / pr:.1f}; share of 10 {te / sp:.3f} (CCF gap {g[a]}); mean 10 reads {te:.2f}, spanning x gap {sp * g[a]:.2f}')
k = [r for r in R if r['K'] == 3]; s = sorted(min(r['size'][1:]) for r in k); print('K=3 runs', len(k), 'smaller subclone cluster size: median', s[len(s) // 2], '<=10 in', sum(x <= 10 for x in s), '; both CCFs within 0.05 in', sum(r['near'] for r in k))
