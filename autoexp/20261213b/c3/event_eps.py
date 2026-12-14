"""C3: per-platform read-pair noise rate eps measured WITHOUT truth labels, from SNV pairs in one multi-SNV event
(<=1 kb apart, same haplotype), vs the label-based rate (same 8-clone label, same hap, any distance on the read).
Metric (both sets): among reads spanning both SNVs with states in {A,R} and not tagged to the opposite hap,
eps = discordant (AR or RA) / reads with >=1 ALT. Also x1's old metric: discordant / all spanning reads (any hp).
SNV hap = benchmark phase, else majority read-hp of ALT reads (>=2 reads, >=80%), as in x1/read_links.py.
Repeat = either SNV in tandem repeat/homopolymer, low mappability or segdup.
Bootstrap: resample events (event pairs: connected components of <=1 kb same-hap chains; label pairs: 1 Mb blocks).
usage: python3 event_eps.py <snv_table.tsv> <reads_dir> <out.tsv> <n_boot> PLATFORM [...]"""
import sys, collections, itertools, random

tab, rdir, out, nboot, plats = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5:]
S = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f))
    lab = r['label'] if r['cls'] in ('truncal', 'private', 'shared_clean') else None
    rep = '1' in (r['trhomo'], r['lowmap'], r['segdup'])
    S[(r['chrom'], int(r['pos']))] = dict(lab=lab, bh=r['bench_hap'] if r['bench_hap'] in ('1', '2') else None, rep=rep)


def dclass(d):
    return 'd1' if d == 1 else 'd2_100' if d <= 100 else 'd101_1000' if d <= 1000 else 'far'


def boot(units, B, rng):
    """units: list of (disc, nalt). returns point, lo, hi of sum(disc)/sum(nalt)"""
    D = sum(u[0] for u in units); N = sum(u[1] for u in units)
    if N == 0: return float('nan'), float('nan'), float('nan')
    v = []
    for _ in range(B):
        d = n = 0
        for _ in range(len(units)):
            u = units[rng.randrange(len(units))]; d += u[0]; n += u[1]
        v.append(d / n if n else 0)
    v.sort()
    return D / N, v[int(0.025 * B)], v[int(0.975 * B) - 1]


O = open(out, 'w')
O.write('platform\tset\tn_pairs\tn_units\treads_ge1alt\tdiscordant\teps\tlo95\thi95\tall_span\teps_x1metric\n')
rng = random.Random(1)
for plat in plats:
    reads = []
    for l in open(f'{rdir}/{plat}.reads.tsv'):
        f = l.rstrip('\n').split('\t')
        st = [(int(x.split(':')[0]), x.split(':')[1]) for x in f[8].split(',')]
        reads.append((f[1], f[4], st))
    hv = collections.defaultdict(collections.Counter)
    for c, hp, st in reads:
        if hp != '0':
            for p, s in st:
                if s == 'A': hv[(c, p)][hp] += 1
    hap = {}
    for k, v in S.items():
        cnt = hv.get(k); inf = None
        if cnt and sum(cnt.values()) >= 2:
            top, n = cnt.most_common(1)[0]
            if n / sum(cnt.values()) >= 0.8: inf = top
        hap[k] = v['bh'] or inf
    # event components: same chrom, consecutive same-hap SNVs <=1 kb (only SNVs with a hap)
    comp = {}; cid = 0
    bych = collections.defaultdict(list)
    for (c, p) in S: bych[c].append(p)
    for c, ps in bych.items():
        ps.sort(); last = {}
        for p in ps:
            h = hap[(c, p)]
            if h is None: continue
            q = last.get(h)
            if q is not None and p - q <= 1000: comp[(c, p)] = comp[(c, q)]
            else: cid += 1; comp[(c, p)] = cid
            last[h] = p
    # per-pair counts
    pc = collections.defaultdict(lambda: [0, 0, 0])  # disc, nalt, allspan
    for c, hp, st in reads:
        for (a, sa), (b, sb) in itertools.combinations(st, 2):
            h = hap.get((c, a))
            if not h or h != hap.get((c, b)): continue
            k = (c, a, b); pc[k][2] += 1
            if sa not in 'AR' or sb not in 'AR' or (hp != '0' and hp != h): continue
            if sa == 'A' or sb == 'A':
                pc[k][1] += 1; pc[k][0] += sa != sb
    sets = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0, 0, 0]))
    for (c, a, b), (d, n, al) in pc.items():
        dc = dclass(b - a); A, Bs = S[(c, a)], S[(c, b)]
        rep = A['rep'] or Bs['rep']
        names = []
        if dc != 'far':
            same_ev = comp.get((c, a)) == comp.get((c, b))
            if same_ev:
                unit = ('ev', comp[(c, a)])
                names += ['event_all_le1kb', 'event_' + dc, 'event_' + dc + '_' + ('repeat' if rep else 'nonrep')]
                if not rep: names.append('event_le1kb_nonrep')
                if not (dc == 'd2_100' and rep): names.append('event_le1kb_excl_rep2_100')
                for nm in names: u = sets[nm][unit]; u[0] += d; u[1] += n; u[2] += al; u[3] += 1
        if A['lab'] is not None and A['lab'] == Bs['lab']:
            unit = ('blk', c, a // 1000000)
            for nm in ['label_same_all', 'label_same_' + ('far_gt1kb' if dc == 'far' else 'le1kb')]:
                u = sets[nm][unit]; u[0] += d; u[1] += n; u[2] += al; u[3] += 1
    for nm in sorted(sets):
        units = list(sets[nm].values())
        e, lo, hi = boot([(u[0], u[1]) for u in units], nboot, rng)
        D = sum(u[0] for u in units); N = sum(u[1] for u in units); AL = sum(u[2] for u in units)
        O.write(f'{plat}\t{nm}\t{sum(u[3] for u in units)}\t{len(units)}\t{N}\t{D}\t{e:.4f}\t{lo:.4f}\t{hi:.4f}\t{AL}\t{D/AL if AL else float("nan"):.4f}\n')
        O.flush()
    print(plat, 'done', flush=True)
O.close()
