"""(B) Wakhan CN segments (CASTLE castle_benchmarks/wakhan/_profiles/wakhan_ont_<line>.bed: chrom start end CN1 CN2).
Per line: share of truth SNVs in each CN state, and B1' (trunk hVAF > 0.8 KS) with balanced = Wakhan 1+1 vs the old proxy,
against the profile sims (autoexp_20261210b_data/simbulk/<line>_e05f02_s1-3; HCC1954 has no sim -> cov 72, truncal 0.5
sims made on demand are NOT made here, it is reported descriptively). usage: wakhan_b1.py"""
import sys, gzip, csv, bisect, collections, statistics as st
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval'); import stats
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'; O = '/bip8_disk/boyu114/autoexp_20261210b_data/simbulk'
W = '/big8_disk/boyu114/benchmark_data/CASTLE/castle_benchmarks/wakhan/_profiles/wakhan_ont_{}.bed'
L = {'HCC1395': 'H1395', 'H1437': 'H1437', 'H2009': 'H2009', 'HCC1937': 'HCC1937', 'HCC1954': 'HCC1954'}
def segs(name):
    s = collections.defaultdict(list)
    for l in open(W.format(name)):
        if l[0] == '#': continue
        f = l.split('\t'); s[f[0]].append((int(f[1]), int(f[2]), int(f[3]), int(f[4])))
    for c in s: s[c].sort()
    return s
def cn(s, c, p):
    v = s.get(c, []); i = bisect.bisect_right([x[0] for x in v], p) - 1
    return (v[i][2], v[i][3]) if i >= 0 and v[i][1] >= p else None
for line, wn in L.items():
    s = segs(wn); rows = stats.read_real(P + line + '.snv.tsv.gz')
    raw = list(csv.DictReader(gzip.open(P + line + '.snv.tsv.gz', 'rt'), delimiter='\t'))
    states = collections.Counter(); w11 = []
    for r, x in zip(raw, rows):
        k = cn(s, r['chrom'], int(r['pos'])); key = 'NA' if k is None else f'{max(k)}+{min(k)}'
        states[key] += 1; x2 = dict(x); x2['balanced'] = key == '1+1'; w11.append(x2)
    n = sum(states.values()); top = ', '.join(f'{k} {v / n:.2f}' for k, v in states.most_common(5))
    agree = sum(1 for a, b in zip(rows, w11) if a['balanced'] and b['balanced']); prox = sum(a['balanced'] for a in rows)
    Rw = stats.summarize(w11, 0.8)['trunk_hvaf']; Rp = stats.summarize(rows, 0.8)['trunk_hvaf']
    out = f'{line}: CN states {top}; proxy-balanced {prox}, of which Wakhan 1+1 {agree}; trunk sites Wakhan {len(Rw)} proxy {len(Rp)}'
    try:
        sims = [stats.summarize(stats.read_sim(f'{O}/{line}_e05f02_s{k}/diplosim.tsv'), 0.8)['trunk_hvaf'] for k in (1, 2, 3)]
        out += f"; B1' profile: Wakhan {st.mean(stats.ks(Rw, x) for x in sims):.3f} proxy {st.mean(stats.ks(Rp, x) for x in sims):.3f}"
    except FileNotFoundError:
        out += '; no sim'
    print(out)
