"""C5: detection of a near-clonal clade. Per tree: final K, K=1->2 LR T and p (A7 log), and whether a non-trunk cluster
holds >= 50% of the true clade SNVs (pos) / any cluster with ccf < 0.99 and >= 20 SNVs exists (called 'detected').
usage: python3 analyze.py <sets_dir>"""
import sys, re, csv, glob, ast
D = sys.argv[1]
def one(W):
    log = open(f'{W}/work/a7c.log').read().strip().splitlines()[-1]
    path = ast.literal_eval(log[log.index('[('):log.rindex(')]') + 2]) if '[(' in log else []
    T, p = (path[0][1], path[0][2]) if path else (0, 1)
    m = list(csv.DictReader(open(f'{W}/a7c_map.tsv'), delimiter='\t'))
    from collections import Counter
    c = Counter((r['clone_id'], r['ccf']) for r in m)
    det = any(float(ccf) < 0.99 and n >= 20 for (k, ccf), n in c.items())
    return T, p, det, len(c)
for x in ('0', '0.93', '0.85'):
    for arm in ('', '_v'):
        rs = [one(W) for W in sorted(glob.glob(f'{D}/c5_x{x}{arm}/s*'))]
        print(f'clade CCF {x:5s} {"VAF-only" if arm else "A7(pairs)":9s} n {len(rs)} | detected {sum(r[2] for r in rs)} | K>=2 {sum(r[3] >= 2 for r in rs)} | T median {sorted(r[0] for r in rs)[len(rs)//2]:.1f} | T list {sorted(round(r[0],1) for r in rs)}')
