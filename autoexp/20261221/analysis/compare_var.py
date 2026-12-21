"""Paired per-tree comparison of two arms on sets x draws (whole tree right summed over draws); two-sided sign test.
usage: python3 analysis/compare.py <armA> <armB> "<sets>" ["<draws>"]"""
import subprocess, sys, collections
from math import comb
a, b, sets = sys.argv[1], sys.argv[2], sys.argv[3]; draws = sys.argv[4] if len(sys.argv) > 4 else '0 1 2'
def rows(arm):
    out = subprocess.run(['python3', 'score_var.py', arm, sets, draws, '--rows'], capture_output=True, text=True).stdout
    s = collections.Counter(); k = collections.Counter()
    for l in out.splitlines():
        if l.startswith('ROW'):
            x = l.split('\t'); s[x[3]] += int(x[9]); k[x[3]] += int(x[8])
    return s, k
(sa, ka), (sb, kb) = rows(a), rows(b)
up = [t for t in sa if sb[t] > sa[t]]; dn = [t for t in sa if sb[t] < sa[t]]; m = len(up) + len(dn)
p = min(1, 2 * sum(comb(m, i) for i in range(min(len(up), len(dn)) + 1)) / 2 ** m) if m else 1
print(f'{a} {sum(sa.values())} -> {b} {sum(sb.values())} | K right {sum(ka.values())} -> {sum(kb.values())} | trees better {len(up)} worse {len(dn)} p {p:.3g}')
print('better', up); print('worse', dn)
