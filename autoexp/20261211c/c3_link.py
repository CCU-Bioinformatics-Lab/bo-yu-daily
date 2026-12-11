#!/usr/bin/env python3
"""C3 (autoexp 20261211c, outer_2 candidate 3): how dense must read linkage be before pairs can ASSIGN SNVs of two equal-CCF
siblings (C2, C3), not just detect them? Graph on C2 U C3 SNVs (same-HP pairs with reads):
  SAME edge: n11 >= 1 and n10 == n01 == 0 (same clone); SIB edge: n11 == 0, n10 >= 1, n01 >= 1 (different siblings).
Signed components (SAME = same colour, SIB = other colour) -> 2-colouring per component; the largest component that holds
at least one SIB edge decides the colour <-> clone map. Reports: share of C2 U C3 SNVs with any edge (linked), share in
the largest component, and assignment accuracy within components that contain a SIB edge (best of the two colourings).
usage: c3_link.py IN_DIR -> linked largest_comp acc_in_sib_comps covered"""
import csv, sys, collections
I = sys.argv[1]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
S = [m for m, c in tc.items() if c in ('2', '3')]; Sset = set(S)
adj = collections.defaultdict(list)
for r in tsv(f'{I}/pairs.tsv'):
    a, b = r['mutation_i'], r['mutation_j']
    if a not in Sset or b not in Sset: continue
    n11, n10, n01 = int(r['n11']), int(r['n10']), int(r['n01'])
    if n11 >= 1 and n10 == 0 and n01 == 0: w = 0
    elif n11 == 0 and n10 >= 1 and n01 >= 1: w = 1
    else: continue
    adj[a].append((b, w)); adj[b].append((a, w))
col, comp = {}, {}
for s in S:
    if s in col or s not in adj: continue
    col[s] = 0; comp[s] = s; st = [s]
    while st:
        u = st.pop()
        for v, w in adj[u]:
            if v not in col: col[v] = col[u] ^ w; comp[v] = s; st.append(v)
members = collections.defaultdict(list)
for m, c in comp.items(): members[c].append(m)
sibcomp = {c for c, ms in members.items() if any(w == 1 for m in ms for _, w in adj[m])}
ok = tot = 0
for c in sibcomp:
    ms = members[c]; a = sum((col[m] == 0) == (tc[m] == '2') for m in ms); ok += max(a, len(ms) - a); tot += len(ms)
largest = max((len(v) for v in members.values()), default=0)
print(f'{len(comp) / len(S):.3f}\t{largest / len(S):.3f}\t{(ok / tot if tot else float("nan")):.3f}\t{tot / len(S):.3f}')
