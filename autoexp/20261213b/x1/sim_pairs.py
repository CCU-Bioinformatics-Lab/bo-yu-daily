"""X1: diplosim _pairs.tsv -> relation of each same-HP SNV pair (same branch / ancestor-descendant / siblings) and
reads that bear on ordering. usage: python3 sim_pairs.py <sim_dir> [...]  (prints one row per dir + total)"""
import sys, collections
tot = collections.Counter()
print('dir\tn_snv\tn_pairs\tsame\tnested\tsibling\treads\tnested_anc-only(10 or 01 toward ancestor)\tnested_desc-only(err)\tsib_pairs_with_both10and01\tsib_reads_10/01\tsame_reads_10/01\tsnv_in_cross_pair')
for d in sys.argv[1:]:
    E = [l.rstrip('\n').split('\t') for l in open(d + '/diplosim_treeedges.tsv')][1:]
    par = {int(c): int(p) for p, c, *_ in E}
    def anc(x):
        s = set()
        while x in par: x = par[x]; s.add(x)
        return s
    T = [l.rstrip('\n').split('\t') for l in open(d + '/diplosim.tsv')]; h = T[0]
    cl = {int(r[h.index('VAR_POS')]): int(r[h.index('CLUSTER')]) for r in T[1:]}
    c = collections.Counter(); cross = set()
    P = [l.rstrip('\n').split('\t') for l in open(d + '/diplosim_pairs.tsv')][1:]
    for r in P:
        i, j = int(r[0]), int(r[1]); n11, n10, n01, n00 = map(int, r[7:11])
        a, b = cl[i], cl[j]; c['pairs'] += 1; c['reads'] += n11 + n10 + n01 + n00
        if a == b: c['same'] += 1; c['same_r'] += n10 + n01
        elif a in anc(b) or b in anc(a):
            c['nested'] += 1; cross |= {i, j}
            # anc-only reads: alt at ancestor, ref at descendant
            good, bad = (n10, n01) if a in anc(b) else (n01, n10)
            c['n_good'] += good; c['n_bad'] += bad
        else:
            c['sib'] += 1; cross |= {i, j}; c['sib_r'] += n10 + n01; c['sib_both'] += (n10 > 0 and n01 > 0)
    c['snv'] = len(cl); c['cross'] = len(cross)
    tot += c
    print(f"{d.split('/')[-1]}\t{c['snv']}\t{c['pairs']}\t{c['same']}\t{c['nested']}\t{c['sib']}\t{c['reads']}\t{c['n_good']}\t{c['n_bad']}\t{c['sib_both']}\t{c['sib_r']}\t{c['same_r']}\t{c['cross']}")
c = tot
print(f"TOTAL\t{c['snv']}\t{c['pairs']}\t{c['same']}\t{c['nested']}\t{c['sib']}\t{c['reads']}\t{c['n_good']}\t{c['n_bad']}\t{c['sib_both']}\t{c['sib_r']}\t{c['same_r']}\t{c['cross']}")
