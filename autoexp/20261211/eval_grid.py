"""autoexp 20261211 PROTOCOL scoring. usage: eval_grid.py <cfg_dir> <feature> <seed_off>  -> TSV, one row per tree.
count/compat: autoexp/20261208b/score_clusters.py (unchanged); trunk_split/over/under/rel/tree_exact: autoexp/20261210b/abl/eval_ablation.py
definitions; found/pure per subclone (autoexp/20261210b/bold/missed_pure.py, on the MAP tree's clone_id), by true CCF band,
pure also at 0.6 / 0.8 thresholds (PROTOCOL loophole)."""
import csv, sys, collections, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b'); sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
os.chdir('/bip8_disk/boyu114/main_work')
from score_clusters import score
from score_relations import tree_score
W, F, off = sys.argv[1], sys.argv[2], int(sys.argv[3])
IN, CD, RD = f'{W}/in', f'{W}/{F}/clusters', f'{W}/{F}/run'
BANDS = ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8']
band = lambda c: BANDS[0] if c < 0.2 else BANDS[1] if c < 0.5 else BANDS[2] if c < 0.8 else BANDS[3]
cols = ['seed', 'n_clones', 'k_pre', 'k_true', 'k_detect', 'count_ok', 'detect_ok', 'compat_ok', 'trunk_split', 'over', 'under',
        'rel_ok', 'rel_tot', 'tree_exact'] + [f'{p}_{b}' for b in BANDS for p in ('n', 'found', 'pure', 'pure60', 'pure80')]
print('\t'.join(cols))
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for s in range(off + 1, off + 21):
    ncl = 3 if s - off <= 10 else 5
    if not (os.path.exists(f'{CD}/clusters_s{s}.tsv') and os.path.exists(f'{RD}/r_s{s}_map.tsv')):
        print('\t'.join([str(s), str(ncl)] + ['NA'] * (len(cols) - 2))); continue
    r = score(IN, CD, s)
    tt = tsv(f'{IN}/in{s}/truth_tree.tsv'); tree = {x['clone']: x['parent'] for x in tt}
    ccf = {x['clone']: float(x['true_ccf']) for x in tt}
    trunk = [c for c, p in tree.items() if p == 'root'][0]
    tc = {x['mutation_id']: x['clone'] for x in tsv(f'{IN}/in{s}/truth.tsv')}
    cl = {x['mutation_id']: x['cluster_id'] for x in tsv(f'{CD}/clusters_s{s}.tsv')}
    cnt = sorted(collections.Counter(cl[m] for m in cl if tc.get(m) == trunk).values(), reverse=True)
    split = int(len(cnt) >= 2 and cnt[1] >= 20)
    t = tree_score(IN, CD, RD, s); ok, tot = t if t else (None, None)
    exact = int(bool(r['count_ok']) and t is not None and ok == tot)
    # found / pure on the MAP tree
    ic = {x['mutation_id']: x['clone_id'] for x in tsv(f'{RD}/r_s{s}_map.tsv')}
    by = collections.defaultdict(collections.Counter); size = collections.Counter(ic.values())
    for m, c in tc.items():
        if m in ic: by[c][ic[m]] += 1
    maj = {c: v.most_common(1)[0][0] for c, v in by.items()}; owners = collections.Counter(maj.values())
    B = collections.Counter()
    for c, v in by.items():
        if c == trunk: continue
        n = sum(v.values()); k = maj[c]; found = v[k] / n >= 0.5 and owners[k] == 1; pur = v[k] / size[k]
        b = band(ccf[c]); B['n_' + b] += 1; B['found_' + b] += found
        B['pure_' + b] += found and pur >= 0.7; B['pure60_' + b] += found and pur >= 0.6; B['pure80_' + b] += found and pur >= 0.8
    row = [s, ncl, r['k_pre'], r['k_true'], r['k_detect'], r['count_ok'], r['detect_ok'], r['compat_ok'], split,
           int(r['k_pre'] > r['k_detect']), int(r['k_pre'] < r['k_detect']), ok, tot, exact] + [B[c] for c in cols[14:]]
    print('\t'.join('NA' if v is None else str(v) for v in row))
