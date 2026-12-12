"""M2 (2026-12-12b): true-parameter detectability of each subclone at 40x (1+1, purity 1: VAF on the SNV's own HP = CCF).
For each tree: LL_true (true CCF per clone, binomial on own-HP counts) minus the best LL after merging one pair of clones into one
(MLE CCF of the merged set). delta > BIC penalty (2 extra params: centre + weight, log(n_snv)) -> identifiable.
usage: python3 detect.py <tree data root with s*/in> > detect.txt"""
import sys, csv, math, collections, itertools
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
def ll(a, n, p):
    p = min(max(p, 1e-6), 1 - 1e-6); return a * math.log(p) + (n - a) * math.log(1 - p)
root = sys.argv[1]
print('seed\tshape\tclone_pair_merged\tn_snv\tccf_a\tccf_b\tdelta\tpenalty\tidentifiable\tzero_alt_by_clone')
for shape, ss in (('linear', L), ('branch', B)):
    for s in ss:
        I = f'{root}/s{s}/in'; tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
        ccf = {r['clone']: float(r['true_ccf']) for r in tsv(f'{I}/truth_tree.tsv')}
        obs = collections.defaultdict(list)
        for r in tsv(f'{I}/data_hp.tsv'):
            h = r['snv_hp'].lower()
            if h == 'na': obs[tc[r['mutation_id']]].append((0, int(r['ref_counts']), 0.5))   # no alt read: unphased; VAF = CCF/2 on total
            else: a = int(r[f'alt_{h}']); obs[tc[r['mutation_id']]].append((a, a + int(r[f'ref_{h}']), 1.0))
        base = {c: sum(ll(a, n, f * ccf[c]) for a, n, f in v) for c, v in obs.items()}
        best = None
        for c1, c2 in itertools.combinations(obs, 2):
            v = obs[c1] + obs[c2]; p = sum(a for a, n, f in v) / sum(n * f for a, n, f in v)
            d = base[c1] + base[c2] - sum(ll(a, n, f * p) for a, n, f in v)
            if best is None or d < best[0]: best = (d, c1, c2)
        d, c1, c2 = best; pen = math.log(sum(len(v) for v in obs.values()))
        small = c1 if len(obs[c1]) < len(obs[c2]) else c2
        print(s, shape, f'{c1}+{c2}', min(len(obs[c1]), len(obs[c2])), round(ccf[c1], 3), round(ccf[c2], 3), round(d, 1), round(pen, 1), int(d > pen), ' '.join(f'{c}:{sum(a == 0 for a, n, f in v)}/{len(v)}' for c, v in sorted(obs.items())), sep='\t')
