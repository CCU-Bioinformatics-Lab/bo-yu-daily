"""Siblings drawn as parent-child by last week's method: are there reads that rule out parent-child? For true siblings A (larger CCF) and B on the same HP:
'B only' = read with B's SNV and not A's (proves B is not inside A); 'both' should be 0. Also the same reads between the two RECONSTRUCTED clusters (what the tree step sees).
usage: python3 sib_reads.py > sib_reads.txt"""
from why_lastweek import T, info
import collections
for s in T.S:
    if T.R['lastweek', 0, s][2] != 'branch': continue
    out = []
    for q in range(5):
        tp, ks, ccf, n, pre, post, t = info(q, s)
        a, b = sorted([c for c in tp if tp[c] in tp], key=lambda c: -ccf[c])[:2]
        W = f'{T.D}q{q}/s{s}'; tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}
        lab = {r['mutation_id']: r['clone_id'] for r in T.tsv(f'{W}/tree/lastweek.tsv')}
        x = collections.Counter(); y = collections.Counter()
        inv = {}  # reconstructed clusters that are mostly a / mostly b
        for k, v in post.items(): inv.setdefault(v.most_common(1)[0][0], k) if v.most_common(1)[0][0] not in inv else None
        for r in T.tsv(W + '/in/pairs.tsv'):
            i, j = r['mutation_i'], r['mutation_j']; v = [int(r[k]) for k in ('n11', 'n10', 'n01', 'n00')]
            for L, A, B, c in ((tc, a, b, x), (lab, inv.get(a), inv.get(b), y)):
                if (L.get(i), L.get(j)) == (A, B): w = v
                elif (L.get(j), L.get(i)) == (A, B): w = [v[0], v[2], v[1], v[3]]
                else: continue
                c['pairs'] += 1; c['both'] += w[0]; c['Aonly'] += w[1]; c['Bonly'] += w[2]
        out.append((T.R['lastweek', q, s][1], T.R['joint', q, s][1], dict(x), 'recon', dict(y)))
    print(s, 'ccf', ccf[a], ccf[b], 'snv', n[a], n[b], 'lastweek ok', sum(o[0] for o in out), 'joint ok', sum(o[1] for o in out))
    for o in out: print('   ', *o)
