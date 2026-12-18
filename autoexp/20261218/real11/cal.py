"""ML calibration of the site-error model on labelled clonal SNVs (simulated reference; the same could be run on HG008 truncal SNVs).
ref reads r_i of n_i: (1-PI) beta-binomial(mean EA, variance RV*EA^2) + PI binomial(RATE). usage: python3 cal.py"""
import csv, glob, numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln as g, betaln
r, n = [], []
for W in glob.glob('/bip8_disk/boyu114/autoexp_20261218_data/sets/cref/s*/in/pairs.tsv'):
    for q in csv.DictReader(open(W.replace('pairs.tsv', 'data_hp.tsv')), delimiter='\t'):
        h = q['snv_hp'].lower()
        if h in ('hp1', 'hp2'): a, b = int(q['alt_' + h]), int(q['ref_' + h]); r.append(b); n.append(a + b)
r, n = np.array(r, float), np.array(n, float); lc = g(n + 1) - g(r + 1) - g(n - r + 1)
def nll(t):
    ea, rv, pi, ra = np.exp(t[0]), np.exp(t[1]), 1 / (1 + np.exp(-t[2])), 1 / (1 + np.exp(-t[3])); rho = np.clip(rv * ea ** 2 / (ea * (1 - ea)), 1e-8, .9); k = (1 - rho) / rho
    return -np.logaddexp(np.log1p(-pi) + lc + betaln(r + ea * k, n - r + (1 - ea) * k) - betaln(ea * k, (1 - ea) * k), np.log(pi) + lc + r * np.log(ra) + (n - r) * np.log1p(-ra)).sum()
b = min((minimize(nll, [np.log(.014), np.log(v), -4.5, w], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-5, fatol=1e-4)) for v in (.5, 3) for w in (-.5, -1)), key=lambda o: o.fun).x
print(f'sites {len(r)} EA {np.exp(b[0]):.5f} RV {np.exp(b[1]):.3f} PI {1/(1+np.exp(-b[2])):.5f} RATE {1/(1+np.exp(-b[3])):.4f}')
