"""Realism check: within-cluster VAF variance / independent-binomial expectation in diplosim output, the same logic as
x1/focus_vaf.py (clusters = consecutive SNVs <= 1 kb apart, all on one HP, every SNV depth >= 10; ratio = median over
clusters of var(VAF, ddof 1) / mean(p(1-p)/n)). HG008 (>= 3 SNVs): ONT 0.10, PacBio/UL ~0.15.
usage: python3 sim_focus_vaf.py <label> <diplosim_out_dir>...   prints >=3-SNV and >=2-SNV results"""
import sys, csv, collections, numpy as np
lab, dirs = sys.argv[1], sys.argv[2:]
for mn in (3, 2):
    obs, exp = [], []
    for d in dirs:
        R = list(csv.DictReader(open(f'{d}/diplosim.tsv'), delimiter='\t'))
        by = collections.defaultdict(list)
        for r in R: by[r['CHR']].append((int(r['POS']), r['ALLELE'], int(r['VAR_COUNT']), int(r['DEPTH'])))
        for v in by.values():
            v.sort(); grp = [v[0]]
            for x in v[1:] + [(10**12, '', 0, 0)]:
                if x[0] - grp[-1][0] <= 1000: grp.append(x); continue
                if len(grp) >= mn and len({g[1] for g in grp}) == 1:
                    n = np.array([g[3] for g in grp]); a = np.array([g[2] for g in grp])
                    if (n >= 10).all():
                        p = a.sum() / n.sum(); e = np.mean(p * (1 - p) / n)
                        if e > 0: obs.append((a / n).var(ddof=1)); exp.append(e)
                grp = [x]
    obs, exp = np.array(obs), np.array(exp)
    print(f'{lab}\t>={mn} SNV\tclusters {len(obs)}\tmedian var {np.median(obs):.4f}\tbinomial exp {np.median(exp):.4f}\tratio median {np.median(obs / exp):.2f}\tratio mean {np.mean(obs / exp):.2f}')
