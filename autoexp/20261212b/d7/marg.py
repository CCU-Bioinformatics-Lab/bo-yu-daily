"""D7 diagnostic for SURPRISE 7 (haploclone draws ambiguous branching trees as linear): with TRUE clusters and VAF only (no pairs),
compare linear vs branching by (a) max likelihood over feasible CCFs and (b) likelihood integrated over the feasible CCF region
(uniform prior on a grid; what a marginal-likelihood sampler like haploclone/PhyClone does). Trunk = highest-CCF cluster, the two
subclones a > b. Linear: b <= a <= c0; branching: a + b <= c0. Only true branching trees with CCF sum <= trunk (ambiguous by VAF).
usage: python3 d7/marg.py <root with s*/in> seeds... > out"""
import sys, csv, numpy as np
from scipy.special import logsumexp
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
G = np.linspace(0.0025, 0.9975, 200)
def cl_ll(W):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    ll = {}
    for r in tsv(f'{W}/in/data_hp.tsv'):
        h = r['snv_hp'].lower()
        if h == 'na': continue
        a = int(r[f'alt_{h}']); n = a + int(r[f'ref_{h}']); c = tc[r['mutation_id']]
        ll[c] = ll.get(c, 0) + a * np.log(G) + (n - a) * np.log1p(-G)
    return ll
root = sys.argv[1]; cnt = {'max_lin': 0, 'max_br': 0, 'int_lin': 0, 'int_br': 0}; n = 0
for s in sys.argv[2:]:
    W = f'{root}/s{s}'; tt = tsv(f'{W}/in/truth_tree.tsv'); par = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
    subs = [c for c in par if par[c] != 'root']
    if len(set(par[c] for c in subs)) != 1 or len(subs) != 2: continue   # only branching trees
    ll = cl_ll(W); t = [c for c in par if par[c] == 'root'][0]
    a, b = sorted(subs, key=lambda c: -ccf[c])
    L0, La, Lb = ll[t][:, None, None], ll[a][None, :, None], ll[b][None, None, :]
    C0, CA, CB = G[:, None, None], G[None, :, None], G[None, None, :]
    J = L0 + La + Lb
    lin = (CB <= CA) & (CA <= C0); br = (CA + CB <= C0)
    if not (br & (CA >= CB)).any(): continue
    n += 1
    mx_l, mx_b = J[lin].max(), J[br].max()
    in_l = logsumexp(J[lin]) - np.log(lin.sum()); in_b = logsumexp(J[br]) - np.log(br.sum())
    cnt['max_lin' if mx_l > mx_b + 1e-9 else 'max_br'] += 1
    cnt['int_lin' if in_l > in_b else 'int_br'] += 1
    print(s, round(ccf[t], 3), round(ccf[a], 3), round(ccf[b], 3), 'max', round(mx_l - mx_b, 2), 'int', round(in_l - in_b, 2))
print('branching trees', n, cnt)
