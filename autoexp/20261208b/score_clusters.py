"""Score pre-cluster files against diplosim truth (autoexp 20261208b PROTOCOL, objective 1).
Per tree: k_pre (clusters), k_true, k_detect (true clones merged when CCF differs < 0.05, then
clones with CCF < 0.05 or < 15 SNVs dropped; trunk always kept), count_ok, detect_ok,
compat_ok (count_ok and the true shape is in the sum-rule-compatible set).
Usage: python3 score_clusters.py IN_DIR CLUSTER_DIR SEED_FROM SEED_TO [OUT_TSV]"""
import csv, sys, collections
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '20261208'))
import feasible_trees as F

def truth(IN, s):
    t = list(csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t'))
    n = collections.Counter(r['clone'] for r in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t'))
    return t, n

def k_detect(t, n):
    cl = sorted(((float(r['true_ccf']), n.get(r['clone'], 0)) for r in t), reverse=True)
    groups = []
    for c, m in cl:
        if groups and groups[-1][0] - c < 0.05:
            groups[-1][1] += m
        else:
            groups.append([c, m])
    return sum(1 for i, (c, m) in enumerate(groups) if i == 0 or (c >= 0.05 and m >= 15))

def ccfs_cn(data_hp, clusters):
    """Cluster CCF (pooled own-HP VAF) from SNVs whose haplotype has one copy only (same as
    feasible_trees.ccfs when every haplotype has one copy). Added 19:58 for attempt 26 (CNA)."""
    import math
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(clusters), delimiter='\t')}
    a, d = collections.Counter(), collections.Counter(); seen = set()
    for r in csv.DictReader(open(data_hp), delimiter='\t'):
        if r['snv_hp'] == 'NA': continue
        h = r['snv_hp'][-1]
        if abs(float(r.get('cn_hp' + h, '1')) - 1.0) > 0.05:
            if int(r['alt_hp' + h]) > 0: seen.add(cl[r['mutation_id']])
            continue
        c = cl[r['mutation_id']]; a[c] += int(r['alt_hp' + h]); d[c] += int(r['alt_hp' + h]) + int(r['ref_hp' + h])
    out = {c: (a[c] / d[c], math.sqrt(max(a[c] / d[c] * (1 - a[c] / d[c]), 1e-4) / d[c])) for c in d if d[c] > 0}
    for c in seen - set(out): out[c] = (0.0, 1.0)  # cluster with only multi-copy SNVs (alt > 0)
    return out

def score(IN, CD, s):
    t, n = truth(IN, s)
    cc = ccfs_cn(f'{IN}/in{s}/data_hp.tsv', f'{CD}/clusters_s{s}.tsv')
    k_pre, k_true, k_det = len(cc), len(t), k_detect(t, n)
    tp = {r['clone']: r['parent'] for r in t if r['parent'] != 'root'}
    troot = [r['clone'] for r in t if r['parent'] == 'root'][0]
    compat = 0
    if k_pre == k_true:
        root = max(cc, key=lambda c: cc[c][0])
        compat = int(F.shape(tp, troot) in {F.shape(p, root) for p in F.feasible(cc)})
    return dict(seed=s, k_pre=k_pre, k_true=k_true, k_detect=k_det, count_ok=int(k_pre == k_true),
                detect_ok=int(k_pre == k_det), compat_ok=compat)

if __name__ == '__main__':
    IN, CD, a, b = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    rows = [score(IN, CD, s) for s in range(a, b + 1)]
    if len(sys.argv) > 5:
        with open(sys.argv[5], 'w', newline='') as fh:
            w = csv.DictWriter(fh, rows[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(rows)
    tot = lambda k: sum(r[k] for r in rows)
    print(f"trees {len(rows)}  count_ok {tot('count_ok')}  detect_ok {tot('detect_ok')}  compat_ok {tot('compat_ok')}  "
          f"under(vs detect) {sum(r['k_pre'] < r['k_detect'] for r in rows)}  over {sum(r['k_pre'] > r['k_detect'] for r in rows)}")


def k_oracle(IN, s):
    """Oracle detectable count: start from the true clones with their true SNV memberships (SNVs
    with alt > 0 on their own HP), and merge the CCF-adjacent pair whose merge lowers BIC most,
    while any merge lowers BIC. Upper bound for any hVAF + BIC method (see PROTOCOL appendix)."""
    import math
    t, _ = truth(IN, s)
    clone_of = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t')}
    ccf = {r['clone']: float(r['true_ccf']) for r in t}
    obs = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{IN}/in{s}/data_hp.tsv'), delimiter='\t'):
        if r['snv_hp'] == 'NA':
            continue
        h = r['snv_hp'][-1]; a = int(r['alt_hp' + h]); d = a + int(r['ref_hp' + h])
        if abs(float(r.get('cn_hp' + h, '1')) - 1.0) > 0.05:
            continue
        if a > 0:
            obs[clone_of[r['mutation_id']]].append((a, d))
    def ll(pts):
        A = sum(a for a, d in pts); D = sum(d for a, d in pts)
        p = min(max(A / D, 1e-6), 1 - 1e-6)
        return sum(a * math.log(p) + (d - a) * math.log(1 - p) - math.log(1 - (1 - p) ** d) for a, d in pts)
    groups = [obs[c] for c in sorted(obs, key=lambda c: -ccf[c])]
    n = sum(len(g) for g in groups)
    pen = 2 * math.log(n)  # one rate + one weight per extra group
    while len(groups) > 1:
        gains = [(ll(groups[i]) + ll(groups[i + 1]) - ll(groups[i] + groups[i + 1])) * 2 - pen for i in range(len(groups) - 1)]
        i = min(range(len(gains)), key=lambda j: gains[j])
        if gains[i] >= 0:
            break
        groups[i:i + 2] = [groups[i] + groups[i + 1]]
    return len(groups)
