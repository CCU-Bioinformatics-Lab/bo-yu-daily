"""autoexp 20261215 meth line: does a child clade (E={SC14,SC28}) have its own methylation change beyond what it inherits
from its parent clade (D={SC14,SC24,SC28,SC9})?
Per SNV: h = majority HP of alt reads; Delta = mean(alt reads on h) - mean(ref reads on h) (same-hap ref = cells without the SNV),
read level = fraction of CpG calls with 5mC prob >= 0.5. Mixing weights = pooled same-hap VAF of each group (= cell fraction).
Populations (nested chain A > D > E): P0 = non-A (3E4-like), P1 = A-D, P2 = D-E, P3 = E; read mean of pop k = locus + m_k.
Simple model (m0 = m1 = 0): Delta_D = (P2 m2 + P3 m3)/d ; Delta_E = m3 - P2 m2/(1-e).  inheritance-only m3 = m2 ->
  Delta_E_pred = Delta_D (1-d)/(1-e).   child-own c = m3 - m2 solved exactly from the two equations.
Full model (m1 = 0, m0 free, uses A too): 3 equations, 3 unknowns (m0, m2, m3); inheritance-only prediction from A,D.
Bootstrap: resample SNVs within each group (2000x), recompute everything incl. mixing weights.
usage: python3 analyze.py <meth_dir> <PLATFORM> <out.tsv> [clean|all] [min_cpg]"""
import sys, csv, collections, numpy as np
D, plat, out = sys.argv[1], sys.argv[2], sys.argv[3]
mode = sys.argv[4] if len(sys.argv) > 4 else 'clean'
MINC = int(sys.argv[5]) if len(sys.argv) > 5 else 10
cls = {(r['chrom'], r['pos']): r['cls'] for r in csv.DictReader(open(f'{D}/sites.tsv'), delimiter='\t')}
reads = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/{plat}.meth.tsv'), delimiter='\t'):
    reads[(r['group'], r['chrom'], r['pos'])].append(r)
MET = {'all': ('n_all', 'm_all', MINC), 'solo': ('n_solo', 'm_solo', max(3, MINC // 4)), 'win2kb': ('n_win', 'm_win', max(3, MINC // 4))}


def site_stats(metric):
    nk, mk, mn = MET[metric]; S = collections.defaultdict(list)
    for (g, c, p), rs in reads.items():
        if mode == 'clean' and g != 'T' and cls[(c, p)] != 'shared_clean': continue
        alt = [r for r in rs if r['state'] == 'A' and r['hp'] in ('1', '2')]
        if not alt: continue
        hc = collections.Counter(r['hp'] for r in alt); h, nh = hc.most_common(1)[0]
        if nh / len(alt) < 0.7: continue
        lv = lambda r: int(r[mk]) / int(r[nk]) if int(r[nk]) >= mn else None
        a = [lv(r) for r in alt if r['hp'] == h]; a = [x for x in a if x is not None]
        rsr = [r for r in rs if r['state'] == 'R' and r['hp'] == h]
        ro = [lv(r) for r in rs if r['state'] == 'R' and r['hp'] not in (h, '0')]; ro = [x for x in ro if x is not None]
        rv = [x for x in (lv(r) for r in rsr) if x is not None]
        nalt = sum(r['hp'] == h for r in alt); nrs = len(rsr)
        S[g].append(dict(na=nalt, nr=nrs, d=(np.mean(a) - np.mean(rv)) if a and rv else np.nan,
                         dro=(np.mean(a) - np.mean(ro)) if a and ro else np.nan, nra=len(a), nrr=len(rv),
                         ma=np.mean(a) if a else np.nan))
    return S


def summ(S, idx=None):
    o = {}
    for g, L in S.items():
        L2 = L if idx is None or g not in idx else [L[i] for i in idx[g]]
        na = sum(x['na'] for x in L2); nr = sum(x['nr'] for x in L2)
        ds = np.array([x['d'] for x in L2]); ds = ds[~np.isnan(ds)]
        o[g] = dict(f=na / (na + nr) if na + nr else np.nan, D=ds.mean() if len(ds) else np.nan, sd=ds.std(ddof=1) if len(ds) > 1 else np.nan, n=len(ds))
    return o


def models(o):
    a, d, e = o['A']['f'], o['D']['f'], o['E']['f']; DA, DD, DE = o['A']['D'], o['D']['D'], o['E']['D']
    P0, P1, P2, P3 = 1 - a, a - d, d - e, e
    # simple: unknowns m2, m3
    M = np.array([[P2 / d, P3 / d], [-P2 / (1 - e), 1.0]]); m2, m3 = np.linalg.solve(M, [DD, DE])
    pred_s = DD * (1 - d) / (1 - e)
    # full: unknowns m0, m2, m3 ; rows A, D, E
    F = np.array([[-1.0, P2 / a, P3 / a], [-P0 / (1 - d), P2 / d, P3 / d], [-P0 / (1 - e), -P2 / (1 - e), 1.0]])
    try: m0f, m2f, m3f = np.linalg.solve(F, [DA, DD, DE])
    except np.linalg.LinAlgError: m0f = m2f = m3f = np.nan
    # inheritance-only full: m3 = m2 ; solve m0, m2 from A, D ; predict E
    G = np.array([[-1.0, (P2 + P3) / a], [-P0 / (1 - d), 1.0]])
    m0i, m2i = np.linalg.solve(G, [DA, DD]); pred_f = m2i - (P0 * m0i + P2 * m2i) / (1 - e)
    return dict(a=a, d=d, e=e, DA=DA, DD=DD, DE=DE, DEmDD=DE - DD, pred_s=pred_s, exc_s=DE - pred_s, c_s=m3 - m2, m2_s=m2,
                pred_f=pred_f, exc_f=DE - pred_f, c_f=m3f - m2f, m0_f=m0f)


rng = np.random.default_rng(7); B = 2000
with open(out, 'w') as fo:
    fo.write('platform\tmode\tmetric\tquantity\testimate\tlo95\thi95\tboot_p_le0\n')
    for metric in MET:
        S = site_stats(metric); o = summ(S); base = models(o)
        for g in ['T', 'A', 'B', 'D', 'E', 'C', 'F']:
            if g in o:
                L = S[g]; ro = np.array([x['dro'] for x in L]); ro = ro[~np.isnan(ro)]
                fo.write(f"{plat}\t{mode}\t{metric}\tgroup_{g}\tsites={len(L)};sites_with_delta={o[g]['n']};alt_reads={sum(x['na'] for x in L)};"
                         f"rs_reads={sum(x['nr'] for x in L)};hapVAF={o[g]['f']:.4f};Delta={o[g]['D']:.4f};sd={o[g]['sd']:.4f};"
                         f"alt_minus_otherhap={ro.mean() if len(ro) else float('nan'):.4f}(n={len(ro)})\t\t\t\n")
        bs = collections.defaultdict(list)
        for _ in range(B):
            idx = {g: rng.integers(0, len(L), len(L)) for g, L in S.items()}
            try:
                r = models(summ(S, idx))
                for k, v in r.items(): bs[k].append(v)
            except Exception: pass
        sdE = o['E']['sd']
        for k, v in base.items():
            arr = np.array(bs[k]); arr = arr[np.isfinite(arr)]
            lo, hi = np.percentile(arr, [2.5, 97.5]); p = (arr <= 0).mean()
            fo.write(f"{plat}\t{mode}\t{metric}\t{k}\t{v:.4f}\t{lo:.4f}\t{hi:.4f}\t{p:.3f}\n")
        for k in ('exc_s', 'exc_f', 'DEmDD'):
            arr = np.array(bs[k]) / sdE; arr = arr[np.isfinite(arr)]
            fo.write(f"{plat}\t{mode}\t{metric}\t{k}_per_SNV_SD(E)\t{base[k] / sdE:.3f}\t{np.percentile(arr, 2.5):.3f}\t{np.percentile(arr, 97.5):.3f}\t\n")
print(open(out).read())
