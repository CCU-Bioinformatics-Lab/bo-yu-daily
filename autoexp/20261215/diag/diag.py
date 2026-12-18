"""Diagnose cluster-count failures of an arm (autoexp 20261215 main line, step 1).
For each tree: true clones (truth.tsv) vs predicted clusters (<arm>_map.tsv). Each true clone is mapped to the predicted
cluster holding the majority of its SNVs. Under-split: >=2 true clones map to the same predicted cluster -> report each
merged pair: relation (parent-child / siblings / other), CCF gap, sizes. Over-split: a predicted cluster whose majority
clone is already the majority clone of another cluster (extra cluster) -> report the clone and the extra cluster's size.
usage: python3 diag.py <set_dir> <seed0> <arm>   -> per-tree lines + summary on stdout"""
import sys, csv, collections
D, S0, A = sys.argv[1], int(sys.argv[2]), sys.argv[3]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rows = []; summ = collections.Counter(); gaps = []
for s in range(S0, S0 + 120):
    W = f'{D}/s{s}'
    try:
        tr = tsv(f'{W}/in/truth.tsv'); tt = tsv(f'{W}/in/truth_tree.tsv'); pr = tsv(f'{W}/{A}_map.tsv')
    except FileNotFoundError:
        summ['missing'] += 1; continue
    par = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
    tc = {r['mutation_id']: r['clone'] for r in tr}; pc = {r['mutation_id']: r['clone_id'] for r in pr}
    size = collections.Counter(tc.values())
    cross = collections.Counter((tc[m], pc[m]) for m in tc if m in pc)
    obs = [c for c in size if size[c] > 0]
    to_pred = {c: max(((n, p) for (cc, p), n in cross.items() if cc == c), default=(0, None))[1] for c in obs}
    psize = collections.Counter(pc.values())
    pred_major = {}
    for p in psize:
        pred_major[p] = max(((n, c) for (c, pp), n in cross.items() if pp == p))[1]
    kt, kp = len(obs), len(psize)
    groups = collections.defaultdict(list)
    for c, p in to_pred.items(): groups[p].append(c)
    def anc(a, b):
        x = b
        while x in par:
            x = par[x]
            if x == a: return True
        return False
    merges = []
    for p, cs in groups.items():
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                a, b = cs[i], cs[j]
                rel = 'parent-child' if (par.get(b) == a or par.get(a) == b) else 'ancestor' if (anc(a, b) or anc(b, a)) else 'siblings' if par.get(a) == par.get(b) else 'other'
                small = min(size[a], size[b])
                merges.append((rel, round(abs(ccf[a] - ccf[b]), 3), size[a], size[b], small))
                gaps.append((rel, abs(ccf[a] - ccf[b]), small))
    extra = [(pred_major[p], psize[p]) for p in psize if to_pred.get(pred_major[p]) != p]
    kind = 'k_right' if kt == kp else 'under' if kp < kt else 'over'
    summ[kind] += 1
    rows.append(f's{s}\tK {kt}->{kp}\t{kind}\tmerged {merges}\textra {extra}')
print('\n'.join(rows))
print('summary', dict(summ))
rel = collections.Counter(r for r, _, _ in gaps)
print('merged pairs by relation', dict(rel))
for lo, hi in ((0, .05), (.05, .1), (.1, .15), (.15, .2), (.2, .3), (.3, 1.1)):
    g = [x for x in gaps if lo <= x[1] < hi]
    print(f'  CCF gap {lo}-{hi}: {len(g)} (parent-child {sum(r == "parent-child" for r, _, _ in g)}, small<=50 {sum(sm <= 50 for _, _, sm in g)})')
