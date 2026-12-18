"""x_err analysis: are per-read allele errors at germline het SNPs independent and uniform?
Input: OUT.reads.tsv.gz from read_hets.py. Prints TSV-ish sections to stdout.
Error = read shows the OTHER haplotype's allele at a het site (the ALT<->REF swap diplosim models).
Read HP: majority of informative sites (code 1/2, nearest-variant > 10 bp) with >= 4 sites and >= 70% agree.
Main set: MAPQ >= 20, sites with nd > 10. Site-specific rate p_s from the same reads.
Usage: python3 analyze.py OUT.reads.tsv.gz [--seed 1]
"""
import gzip, sys, collections as co
import numpy as np

path = sys.argv[1]
rng = np.random.default_rng(1)
R = []
with gzip.open(path, 'rt') as f:
    next(f)
    for l in f:
        x = l.rstrip('\n').split('\t')
        arr = lambda s: np.array(s.split(','), dtype=np.int64)
        R.append(dict(chrom=x[2], start=int(x[3]), end=int(x[4]), L=int(x[5]), mapq=int(x[6]), mbq=float(x[7]),
                      de=float(x[8]), rev=int(x[9]), pos=arr(x[11]), q=arr(x[12]), code=arr(x[13]), bq=arr(x[14]),
                      ah=arr(x[15]), nd=arr(x[16])))
print(f'# file {path}\n# primary reads covering >=1 het site in 1+1 windows: {len(R)}')

# ---- 3. read length
L = np.array([r['L'] for r in R]); mq = np.array([r['mapq'] for r in R])
print('\n## 3. read length (reads covering >=1 het site)')
print('set\tn_reads\tp10\tmedian\tp90\tmean')
for nm, m in [('all primary', np.ones(len(R), bool)), ('MAPQ>=20', mq >= 20)]:
    print(f'{nm}\t{m.sum()}\t{np.percentile(L[m],10):.0f}\t{np.median(L[m]):.0f}\t{np.percentile(L[m],90):.0f}\t{L[m].mean():.0f}')
ns = np.array([len(r['pos']) for r in R])
print(f'het sites per read: p10 {np.percentile(ns,10):.0f} median {np.median(ns):.0f} p90 {np.percentile(ns,90):.0f}')

# ---- read HP + switch detection
def hp_call(code):
    inf = (code == 1) | (code == 2)
    n1, n2 = (code == 1).sum(), (code == 2).sum()
    t = n1 + n2
    if t < 4:
        return 0, t, 0
    if n1 / t >= 0.7:
        return 1, t, n1 / t
    if n2 / t >= 0.7:
        return 2, t, n2 / t
    return -1, t, max(n1, n2) / t

def best_switch(code, pos):
    """sites with code 1/2 only. Best single breakpoint: left HP a, right HP b != a, each side >=3 sites, >=80% agree."""
    m = (code == 1) | (code == 2)
    c, p = code[m], pos[m]
    n = len(c)
    if n < 6:
        return None
    is1 = (c == 1).astype(int)
    cs = np.concatenate([[0], np.cumsum(is1)])
    best = None
    for k in range(3, n - 2):
        l1 = cs[k]; r1 = cs[n] - cs[k]
        lf1 = l1 / k; rf1 = r1 / (n - k)
        for a, fl, fr in ((1, lf1, 1 - rf1), (2, 1 - lf1, rf1)):
            if fl >= 0.8 and fr >= 0.8:
                score = fl * k + fr * (n - k)
                if best is None or score > best[0]:
                    best = (score, k, a, p[k - 1], p[k], n)
    return best

for r in R:
    ok = r['nd'] > 10
    r['hp'], r['ninf'], r['agree'] = hp_call(r['code'][ok])
    r['sw'] = best_switch(r['code'][ok], r['pos'][ok]) if r['mapq'] >= 20 else None

# ---- 4. HP switches
print('\n## 4. within-read HP switches (MAPQ>=20, >=6 informative sites, each side >=3 sites & >=80% agree)')
el = [r for r in R if r['mapq'] >= 20 and r['ninf'] >= 6]
sw = [r for r in el if r['sw'] is not None]
print(f'eligible reads\t{len(el)}\nswitch reads\t{len(sw)}\tfraction\t{len(sw)/max(1,len(el)):.4f}')
bp = co.Counter((r['chrom'], r['sw'][3], r['sw'][4]) for r in sw)
rec = sum(v for v in bp.values() if v >= 3)
print(f'switch reads whose breakpoint interval is shared by >=3 reads (likely VCF phasing switch, not read): {rec}')
# depth-normalised: for recurrent intervals, how many eligible reads span them
if sw:
    fr = []
    for r in sw:
        # distance (bp, reference) of breakpoint from read start/end; and fraction along read
        mid = (r['sw'][3] + r['sw'][4]) / 2
        d5 = mid - r['start']; d3 = r['end'] - mid
        fr.append((min(d5, d3), d5 / max(1, r['end'] - r['start'])))
    fr = np.array(fr)
    print('breakpoint distance to nearest read end (bp): p10 %.0f median %.0f p90 %.0f; fraction along alignment: median %.2f'
          % (np.percentile(fr[:, 0], 10), np.median(fr[:, 0]), np.percentile(fr[:, 0], 90), np.median(fr[:, 1])))
    nr = np.array([r['L'] for r in sw]); ne = np.array([r['L'] for r in el])
    print(f'read length median: switch reads {np.median(nr):.0f} vs eligible {np.median(ne):.0f}; '
          f'MAPQ 60 share: {np.mean([r["mapq"]==60 for r in sw]):.3f} vs {np.mean([r["mapq"]==60 for r in el]):.3f}; '
          f'mean BQ median {np.median([r["mbq"] for r in sw]):.1f} vs {np.median([r["mbq"] for r in el]):.1f}')
    # recurrence detail
    top = bp.most_common(5)
    print('top shared intervals:', top)
    # switch rate vs read length
    print('length bin\teligible\tswitch\tfraction')
    for lo, hi in [(0, 10e3), (10e3, 30e3), (30e3, 60e3), (60e3, 1e9)]:
        a = [r for r in el if lo <= r['L'] < hi]; b = [r for r in a if r['sw'] is not None]
        print(f'{lo/1e3:.0f}-{hi/1e3:.0f}kb\t{len(a)}\t{len(b)}\t{len(b)/max(1,len(a)):.4f}')

# ---- main set
def main_set(excl_switch):
    out = []
    for r in R:
        if r['mapq'] < 20 or r['hp'] <= 0:
            continue
        if excl_switch and r['sw'] is not None:
            continue
        ok = (r['nd'] > 10) & ((r['code'] == 1) | (r['code'] == 2))
        hp = r['hp']
        e = (r['code'][ok] != hp).astype(int)
        altside = (r['ah'][ok] == hp)  # read's HP carries ALT at this site -> error is ALT->REF
        out.append(dict(r=r, pos=r['pos'][ok], q=r['q'][ok], bq=r['bq'][ok], e=e, alt=altside, L=r['L']))
    return out

for excl in (False, True):
    M = main_set(excl)
    tag = 'switch reads EXCLUDED' if excl else 'all phased reads'
    E = np.concatenate([m['e'] for m in M]); A = np.concatenate([m['alt'] for m in M])
    print(f'\n######## main set ({tag}): reads {len(M)}, site observations {len(E)}')
    print(f'swap error overall {E.mean():.4f}; ALT->REF {E[A].mean():.4f} (n {A.sum()}); REF->ALT {E[~A].mean():.4f} (n {(~A).sum()})')
    # site rates
    site = co.defaultdict(lambda: [0, 0])
    for m in M:
        for p, e in zip(m['pos'], m['e']):
            s = site[(m['r']['chrom'], int(p))]; s[0] += e; s[1] += 1
    for m in M:
        m['p'] = np.array([site[(m['r']['chrom'], int(p))][0] / site[(m['r']['chrom'], int(p))][1] for p in m['pos']])
        # leave-this-read-out site rate to avoid self-correlation
        cnt = np.array([site[(m['r']['chrom'], int(p))][1] for p in m['pos']])
        err = np.array([site[(m['r']['chrom'], int(p))][0] for p in m['pos']])
        m['p_loo'] = np.where(cnt > 1, (err - m['e']) / np.maximum(1, cnt - 1), E.mean())

    # 1a pair correlation by distance
    bins = [0, 1000, 5000, 20000, 1e12]; names = ['<1kb', '1-5kb', '5-20kb', '>20kb']
    mbq_all = np.array([m['r']['mbq'] for m in M]); thr = np.percentile(mbq_all, 10)
    for bqf in ('any', 'bq20', 'goodreads'):
        sub = []
        for m in M:
            if bqf == 'goodreads' and m['r']['mbq'] < thr:
                continue
            keep = m['bq'] >= 20 if bqf == 'bq20' else np.ones(len(m['e']), bool)
            sub.append((m['r']['chrom'], m['pos'][keep], m['e'][keep]))
        st = co.defaultdict(lambda: [0, 0])
        for c, pos, e in sub:
            for p_, e_ in zip(pos, e):
                x = st[(c, int(p_))]; x[0] += e_; x[1] += 1
        Eall = np.concatenate([e for _, _, e in sub]).mean()
        npair = np.zeros(4); n1 = np.zeros(4); nboth = np.zeros(4); expb = np.zeros(4)
        for c, pos, e in sub:
            n = len(e)
            if n < 2:
                continue
            cnt = np.array([st[(c, int(p_))][1] for p_ in pos]); err = np.array([st[(c, int(p_))][0] for p_ in pos])
            p = np.where(cnt > 1, (err - e) / np.maximum(1, cnt - 1), Eall)  # leave-this-read-out site rate
            iu = np.triu_indices(n, 1)
            d = np.abs(pos[iu[1]] - pos[iu[0]])
            b = np.digitize(d, bins) - 1
            ei, ej = e[iu[0]], e[iu[1]]
            npair += np.bincount(b, minlength=4)[:4]
            n1 += np.bincount(b, weights=ei + ej, minlength=4)[:4]
            nboth += np.bincount(b, weights=ei * ej, minlength=4)[:4]
            expb += np.bincount(b, weights=p[iu[0]] * p[iu[1]], minlength=4)[:4]
        lab = {"any": "all reads, any BQ", "bq20": "both sites BQ>=20", "goodreads": f"drop worst 10% reads by mean BQ (<{thr:.1f}), any BQ"}[bqf]
        print(f'\n## 1a. pair correlation, same read same HP ({lab}); P(e2|e1) over ordered pairs; '
              'expected = sum of leave-read-out site-rate products within this subset')
        print('distance\tpairs\tP(err)\tP(e2|e1)\tratio\tboth_obs\tboth_exp_site\tobs/exp')
        for i in range(4):
            pe = n1[i] / (2 * npair[i]); pc = 2 * nboth[i] / max(1, n1[i])
            print(f'{names[i]}\t{npair[i]:.0f}\t{pe:.4f}\t{pc:.4f}\t{pc/pe:.1f}\t{nboth[i]:.0f}\t{expb[i]:.1f}\t{nboth[i]/max(1e-9,expb[i]):.2f}')

    # 1b errors per read vs independent (site-rate Bernoulli) expectation
    K = np.array([m['e'].sum() for m in M]); N = np.array([len(m['e']) for m in M])
    EK = np.array([m['p_loo'].sum() for m in M]); VK = np.array([(m['p_loo'] * (1 - m['p_loo'])).sum() for m in M])
    sims = []
    for rep in range(5):
        sims.append(np.array([(rng.random(len(m['p_loo'])) < m['p_loo']).sum() for m in M]))
    Kb = np.array([rng.binomial(n, E.mean()) for n in N])
    print('\n## 1b. errors per read: observed vs independent (Poisson-binomial with site rates, 5 sims) vs plain binomial(same mean)')
    print(f'mean errors/read obs {K.mean():.3f} sim {np.mean([s.mean() for s in sims]):.3f}; '
          f'variance obs {K.var():.3f} sim {np.mean([s.var() for s in sims]):.3f} binom {Kb.var():.3f}; '
          f'var ratio obs/sim {K.var()/np.mean([s.var() for s in sims]):.2f}')
    print('errors\tobs_reads\tsim_reads(mean)\tbinom_reads')
    for k in [0, 1, 2, 3, 4, 5, 10, 20]:
        hi = {0: 0, 1: 1, 2: 2, 3: 3, 4: 4, 5: 9, 10: 19, 20: 10**9}[k]
        f = lambda X: ((X >= k) & (X <= hi)).sum()
        lab = str(k) if hi == k else f'{k}-{hi}' if hi < 10**9 else f'>={k}'
        print(f'{lab}\t{f(K)}\t{np.mean([f(s) for s in sims]):.1f}\t{f(Kb)}')
    # concentration: share of reads holding 50% / 80% of errors
    def share(X):
        Xs = np.sort(X)[::-1]; c = np.cumsum(Xs) / Xs.sum()
        return (np.searchsorted(c, 0.5) + 1) / len(X), (np.searchsorted(c, 0.8) + 1) / len(X)
    so, ss = share(K), share(sims[0])
    print(f'fraction of reads holding 50% of errors: obs {so[0]:.4f} sim {ss[0]:.4f}; 80%: obs {so[1]:.4f} sim {ss[1]:.4f}')
    # bad reads: excess errors z-score
    z = (K - EK) / np.sqrt(np.maximum(VK, 1e-9))
    bad = (z > 4) & (K >= 3)
    print(f'"bad reads" (z>4 vs own expectation and >=3 errors): {bad.sum()} of {len(M)} ({bad.mean():.4f}); '
          f'they hold {K[bad].sum()/K.sum():.3f} of errors; sims give {np.mean([((s-EK)/np.sqrt(np.maximum(VK,1e-9))>4).__and__(s>=3).mean() for s in sims]):.5f}')
    rq = lambda key: np.array([m['r'][key] for m in M])
    mbq, de, mapq, Lr = rq('mbq'), rq('de'), rq('mapq'), rq('L')
    print('bad vs other reads: median mean_BQ %.1f vs %.1f; median de %.4f vs %.4f; MAPQ<60 share %.3f vs %.3f; median length %.0f vs %.0f; ninf median %.0f vs %.0f'
          % (np.median(mbq[bad]), np.median(mbq[~bad]), np.median(de[bad]), np.median(de[~bad]),
             np.mean(mapq[bad] < 60), np.mean(mapq[~bad] < 60), np.median(Lr[bad]), np.median(Lr[~bad]), np.median(N[bad]), np.median(N[~bad])))
    # error rate by read-level quality quantiles
    for nm, v in [('mean_BQ', mbq), ('de(divergence)', de), ('read_len', Lr)]:
        qs = np.percentile(v, [0, 10, 25, 50, 75, 90, 100])
        print(f'error rate by read {nm} decile-ish bins:')
        print('bin\treads\tsite_obs\terr_rate\tALT->REF\tREF->ALT')
        for i in range(6):
            sel = (v >= qs[i]) & (v <= qs[i + 1]) if i == 5 else (v >= qs[i]) & (v < qs[i + 1])
            idx = np.where(sel)[0]
            ee = np.concatenate([M[j]['e'] for j in idx]); aa = np.concatenate([M[j]['alt'] for j in idx])
            print(f'{qs[i]:.4g}-{qs[i+1]:.4g}\t{len(idx)}\t{len(ee)}\t{ee.mean():.4f}\t{ee[aa].mean():.4f}\t{ee[~aa].mean():.4f}')
    print('error rate by MAPQ:')
    for lo, hi in [(20, 59), (60, 60)]:
        idx = np.where((mapq >= lo) & (mapq <= hi))[0]
        ee = np.concatenate([M[j]['e'] for j in idx]) if len(idx) else np.array([0])
        print(f'MAPQ {lo}-{hi}\treads {len(idx)}\terr {ee.mean():.4f}')

    if excl:
        continue
    # ---- 2. position along read
    print('\n## 2. error rate by distance from read end (bp along read as sequenced)')
    Q = np.concatenate([m['q'] for m in M]); LL = np.concatenate([np.full(len(m['q']), m['L']) for m in M])
    BQ = np.concatenate([m['bq'] for m in M])
    d5 = Q; d3 = LL - 1 - Q; dn = np.minimum(d5, d3)
    eb = [0, 500, 2000, 10000, 1e12]; en = ['0-500bp', '0.5-2kb', '2-10kb', '>10kb']
    print('bin\tnearest_end_n\terr\tALT->REF\tREF->ALT\tlowBQ<20_share\t|\t5prime_n\terr5\t|\t3prime_n\terr3')
    for i in range(4):
        s = (dn >= eb[i]) & (dn < eb[i + 1]); s5 = (d5 >= eb[i]) & (d5 < eb[i + 1]); s3 = (d3 >= eb[i]) & (d3 < eb[i + 1])
        print(f'{en[i]}\t{s.sum()}\t{E[s].mean():.4f}\t{E[s & A].mean():.4f}\t{E[s & ~A].mean():.4f}\t{(BQ[s]<20).mean():.3f}\t|\t'
              f'{s5.sum()}\t{E[s5].mean():.4f}\t|\t{s3.sum()}\t{E[s3].mean():.4f}')
    # ---- 5. extras
    print('\n## 5. extras')
    # site heterogeneity
    sr = np.array([v[0] / v[1] for v in site.values() if v[1] >= 15]); sn = np.array([v[1] for v in site.values() if v[1] >= 15])
    se = np.array([v[0] for v in site.values() if v[1] >= 15])
    srt = np.sort(se)[::-1]; c = np.cumsum(srt) / max(1, srt.sum())
    simse = rng.binomial(sn, E.mean()); sst = np.sort(simse)[::-1]; cs_ = np.cumsum(sst) / sst.sum()
    print(f'sites with >=15 reads: {len(sr)}; site error rate p50 {np.median(sr):.4f} p90 {np.percentile(sr,90):.4f} p99 {np.percentile(sr,99):.4f}')
    print(f'fraction of sites holding 50% of errors: obs {(np.searchsorted(c,0.5)+1)/len(sr):.4f} vs binomial-same-rate {(np.searchsorted(cs_,0.5)+1)/len(sr):.4f}')
    print(f'sites with error rate >=20%: {(sr>=0.2).sum()} ({(sr>=0.2).mean():.4f}); they hold {se[sr>=0.2].sum()/se.sum():.3f} of errors')
    print(f'sites with rate 0: obs {(se==0).mean():.3f} vs binomial {(simse==0).mean():.3f}')
    # strand
    RV = np.concatenate([np.full(len(m['e']), m['r']['rev']) for m in M])
    print(f'strand: forward reads err {E[RV==0].mean():.4f}, reverse {E[RV==1].mean():.4f}')
    # strand bias per site: error concentrated on one strand?
    # BQ
    print('error by base BQ: ' + '; '.join(f'BQ {lo}-{hi}: {E[(BQ>=lo)&(BQ<=hi)].mean():.4f} (n {((BQ>=lo)&(BQ<=hi)).sum()})'
                                           for lo, hi in [(0, 9), (10, 19), (20, 29), (30, 39), (40, 99)]))
    # does correlation survive conditioning on BQ? errors at adjacent sites with high BQ were covered in 1a(BQ>=20)
    # unphased / ambiguous reads
    nunph = sum(1 for r in R if r['mapq'] >= 20 and r['hp'] == -1); nlow = sum(1 for r in R if r['mapq'] >= 20 and r['hp'] == 0)
    print(f'MAPQ>=20 reads: ambiguous HP (<70% agree, >=4 sites) {nunph}, <4 informative sites {nlow}, of {sum(1 for r in R if r["mapq"]>=20)}')
    allc = np.concatenate([r['code'][r['nd'] > 10] for r in R if r['mapq'] >= 20])
    print(f'MAPQ>=20 site obs: deletion {np.mean(allc==0):.4f}, third base {np.mean(allc==3):.4f}')
    print(f'MAPQ<20 reads: {np.sum(mq<20)} of {len(R)} ({np.mean(mq<20):.4f})')
