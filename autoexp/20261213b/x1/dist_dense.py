"""X1: inter-SNV distances vs uniform nulls, multi-SNV read share (fixed read length), dense windows (>=3 SNVs / 50 kb).
Real: snv_table.tsv (set bench = in_bench==1; set union = all).  Sim: diplosim.tsv positions (CHR, POS) per seed dir.
usage: python3 dist_dense.py <snv_table.tsv> <out_prefix> <sim_dir1> [sim_dir2 ...]"""
import sys, random, bisect, collections, statistics as st
import numpy as np

tab, out, sims = sys.argv[1], sys.argv[2], sys.argv[3:]
rows = [l.rstrip('\n').split('\t') for l in open(tab)]
H = rows[0]; rows = [dict(zip(H, r)) for r in rows[1:]]
BBED = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed'
AUT = {f'chr{i}' for i in range(1, 23)} | {'chrX'}
bed = collections.defaultdict(list)
for l in open(BBED):
    f = l.split('\t')
    if f[0] in AUT: bed[f[0]].append((int(f[1]), int(f[2])))
rng = random.Random(1)
o = open(out + '.txt', 'w')
def w(*a): print(*a, file=o, sep='\t')


def by_chrom(pos):
    d = collections.defaultdict(list)
    for c, p in pos: d[c].append(p)
    return {c: sorted(v) for c, v in d.items()}


def gaps(d):
    return np.array([b - a for v in d.values() for a, b in zip(v, v[1:])])


def null_uniform_bed(d):
    """same count per chromosome, uniform within benchmark bed of that chromosome"""
    out = {}
    for c, v in d.items():
        iv = bed[c]; L = np.cumsum([e - s for s, e in iv]); tot = L[-1]
        u = np.sort(np.random.default_rng(rng.randrange(1 << 30)).integers(0, tot, len(v)))
        k = np.searchsorted(L, u, side='right'); off = u - np.concatenate([[0], L])[k]
        out[c] = sorted(int(iv[j][0] + x) for j, x in zip(k, off))
    return out


def null_bin(d, B=1_000_000):
    """same count per 1 Mb bin, uniform inside the bin (keeps Mb-scale rate variation: CN, replication timing)"""
    g = np.random.default_rng(rng.randrange(1 << 30)); out = {}
    for c, v in d.items():
        cnt = collections.Counter(p // B for p in v)
        out[c] = sorted(int(b * B + x) for b, n in cnt.items() for x in g.integers(0, B, n))
    return out


def multi_share(d, L, reps=20):
    """P(a read of length L that covers a random SNV spans >=2 / >=3 SNVs) = SNV-read incidence share."""
    g = np.random.default_rng(7); n2 = n3 = tot = 0
    for c, v in d.items():
        a = np.array(v)
        for _ in range(reps):
            s = a - g.integers(0, L, len(a))
            k = np.searchsorted(a, s + L, side='left') - np.searchsorted(a, s, side='left')
            n2 += (k >= 2).sum(); n3 += (k >= 3).sum(); tot += len(a)
    return n2 / tot, n3 / tot


def gap_row(name, d):
    g = gaps(d)
    s2, s3 = multi_share(d, 36000); u2, u3 = multi_share(d, 111000); p2, p3 = multi_share(d, 18000)
    w(name, len(g) + len(d), f'{np.median(g):.0f}', *[f'{(g < t).mean():.4f}' for t in (1000, 10000, 50000)],
      f'{p3:.4f}', f'{s3:.4f}', f'{u3:.4f}', f'{s2:.4f}')


w('# inter-SNV distance (consecutive, same chrom) and multi-SNV read share (fixed read length; share of SNV-read incidences on reads spanning >=3 SNVs)')
w('set', 'n_snv', 'median_gap', 'gap<1kb', 'gap<10kb', 'gap<50kb', '>=3_at18kb', '>=3_at36kb', '>=3_at111kb', '>=2_at36kb')
sets = {'bench': [(r['chrom'], int(r['pos'])) for r in rows if r['in_bench'] == '1' and r['chrom'] in AUT],
        'union': [(r['chrom'], int(r['pos'])) for r in rows if r['chrom'] in AUT]}
for nm, pos in sets.items():
    d = by_chrom(pos)
    gap_row(f'real_{nm}', d)
    for k in range(3): gap_row(f'nullBed_{nm}_r{k}', null_uniform_bed(d))
    for k in range(3): gap_row(f'nullMb_{nm}_r{k}', null_bin(d))
for sd in sims:
    sr = [l.rstrip('\n').split('\t') for l in open(sd + '/diplosim.tsv')]
    h = sr[0]; ci, pi = h.index('CHR'), h.index('POS')
    gap_row('diplosim_' + sd.rstrip('/').split('/')[-1], by_chrom([(r[ci], int(r[pi])) for r in sr[1:]]))

# ---- dense windows on bench and union
def dense(d, W=50000, K=3):
    flag = {}
    for c, v in d.items():
        for i in range(len(v) - K + 1):
            if v[i + K - 1] - v[i] <= W:
                for j in range(i, i + K): flag[(c, v[j])] = 1
    # windows: merge flagged SNVs with gap <= W
    win = []
    for c, v in d.items():
        cur = []
        for p in v:
            if (c, p) not in flag: continue
            if cur and p - cur[-1] > W: win.append((c, cur)); cur = []
            cur.append(p)
        if cur: win.append((c, cur))
    return flag, win

R = {(r['chrom'], int(r['pos'])): r for r in rows}
def frac(xs, key, val='1'):
    xs = list(xs); return f"{sum(R[x][key] == val for x in xs)}/{len(xs)} ({sum(R[x][key] == val for x in xs) / max(1, len(xs)):.3f})"

for nm, pos in sets.items():
    d = by_chrom(pos); flag, win = dense(d)
    dn = [x for x in pos if x in flag]; sp = [x for x in pos if x not in flag]
    w(f'\n# dense windows ({nm}): >=3 SNVs within 50 kb; {len(win)} windows, {len(dn)} SNVs in them / {len(pos)}')
    nb, nm_ = null_uniform_bed(d), null_bin(d)
    w('null expectation of SNVs in dense windows', f'uniform-in-bed {len(dense(nb)[0])}', f'uniform-in-1Mb-bin {len(dense(nm_)[0])}')
    w('feature', 'dense', 'sparse')
    for k in ('segdup', 'lowmap', 'otherdiff', 'trhomo', 'notdifficult', 'in_benchbed', 'tcw', 'in_bench'):
        w(k, frac(dn, k), frac(sp, k))
    for lab in ('truncal', 'private', 'shared_clean', 'shared_lost', 'shared_absent_in_loh', ''):
        w('cls=' + (lab or 'unlabelled'), frac(dn, 'cls', lab), frac(sp, 'cls', lab))
    for t in ('1', '2', '3'):
        w('tcn=' + t, frac(dn, 'tcn', t), frac(sp, 'tcn', t))
    w('vaf dense', dict(collections.Counter(R[x]['vaf'][:5] for x in dn).most_common(6)))
    w('vaf sparse', dict(collections.Counter(R[x]['vaf'][:5] for x in sp).most_common(6)))
    sub = lambda xs: collections.Counter(R[x]['context'][1:6] for x in xs)
    w('substitution dense', dict(sub(dn).most_common()))
    w('substitution sparse', dict(sub(sp).most_common()))
    # window-level: size, span, strand coordination, label homogeneity
    sizes = [len(v) for _, v in win]
    w('window size median/max', st.median(sizes), max(sizes), 'span median kb', st.median([(v[-1] - v[0]) / 1000 for _, v in win]))
    coord = n_c = 0; same_lab = n_l = 0; tcw_w = 0
    wr = open(out + f'_windows_{nm}.tsv', 'w')
    wr.write('chrom\tstart\tend\tn\tn_tcw\tstrandC\tstrandG\tsubs\tlabels\tsegdup\tlowmap\tmin_gap\n')
    for c, v in win:
        rs = [R[(c, p)] for p in v]
        cg = [r['strand'] for r in rs if r['strand'] in 'CG' and r['strand'] != '.']
        if len(cg) >= 3:
            n_c += 1; coord += (len(set(cg)) == 1)
        labs = [r['label'] for r in rs if r['label']]
        if len(labs) >= 2:
            n_l += 1; same_lab += (len(set(labs)) == 1)
        tcw_w += sum(int(r['tcw']) for r in rs) >= 2
        wr.write(f"{c}\t{v[0]}\t{v[-1]}\t{len(v)}\t{sum(int(r['tcw']) for r in rs)}\t{cg.count('C')}\t{cg.count('G')}\t"
                 f"{','.join(r['context'][1:6] for r in rs)}\t{';'.join(r['label'] or '-' for r in rs)}\t"
                 f"{sum(r['segdup'] == '1' for r in rs)}\t{sum(r['lowmap'] == '1' for r in rs)}\t{min(b - a for a, b in zip(v, v[1:]))}\n")
    # expected strand coordination if C/G ref random: windows with >=3 C/G-ref SNVs all same strand
    w('windows with >=3 C/G-ref SNVs all on one ref strand', f'{coord}/{n_c}', 'windows with >=2 TCW SNVs', f'{tcw_w}/{len(win)}')
    w('windows with >=2 labelled SNVs all same label', f'{same_lab}/{n_l}')
    # kataegis (Alexandrov 2013): >=6 consecutive SNVs, mean inter-mutation distance <= 1 kb
    kat = 0; katn = 0
    for c, v in d.items():
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[j + 1] - v[j] <= 2000: j += 1
            if j - i + 1 >= 6 and (v[j] - v[i]) / (j - i) <= 1000: kat += 1; katn += j - i + 1
            i = j + 1
    w('kataegis foci (>=6 SNVs, mean gap <=1 kb)', kat, 'SNVs', katn)
o.close()
