"""X1: what do multi-SNV reads link?  Input: snv_table.tsv + <PLATFORM>.reads.tsv from read_scan.py.
Tree labels = 8-clone pattern for cls truncal / private / shared_clean (shared_lost etc. = 'lossy', treated as unlabelled).
Relation of two labels (sets of clones): same, nested (one strictly inside the other = ancestor/descendant), sibling
(disjoint), conflict (partial overlap).
usage: python3 read_links.py <snv_table.tsv> <reads_dir> <out.txt> PLATFORM [...]"""
import sys, collections, itertools

tab, rdir, out, plats = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
S = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f))
    lab = frozenset(r['label'].split(',')) if r['cls'] in ('truncal', 'private', 'shared_clean') else None
    S[(r['chrom'], int(r['pos']))] = dict(lab=lab, hap=r['bench_hap'] if r['bench_hap'] in ('1', '2') else None,
                                          bench=r['in_bench'] == '1', cls=r['cls'] or 'unl')
O = open(out, 'w')
def w(*a): print(*a, file=O, sep='\t')


def rel(a, b):
    if a is None or b is None: return 'unlabelled'
    if a == b: return 'same'
    if a < b or b < a: return 'nested'
    if not (a & b): return 'sibling'
    return 'conflict'


def name(l):
    if l is None: return '-'
    return 'truncal' if len(l) == 8 else '+'.join(sorted(l))


for plat in plats:
    reads = []
    for l in open(f'{rdir}/{plat}.reads.tsv'):
        f = l.rstrip('\n').split('\t')
        st = [(int(x.split(':')[0]), x.split(':')[1]) for x in f[8].split(',')]
        reads.append((f[1], int(f[4]), st))
    # SNV hap: benchmark phase, else majority hp of alt reads (>=2 reads, >=80%)
    hv = collections.defaultdict(collections.Counter)
    for c, hp, st in reads:
        if hp:
            for p, s in st:
                if s == 'A': hv[(c, p)][hp] += 1
    hap = {}
    agree = n_ag = 0
    for k, v in S.items():
        cnt = hv.get(k, collections.Counter()); t = sum(cnt.values())
        inf = None
        if t >= 2:
            top, n = cnt.most_common(1)[0]
            if n / t >= 0.8: inf = str(top)
        if v['hap'] and inf: n_ag += 1; agree += v['hap'] == inf
        hap[k] = v['hap'] or inf
    w(f'## {plat}: {len(reads)} reads spanning >=2 SNVs; read-hp vs benchmark phase agreement {agree}/{n_ag}')
    hpc = collections.Counter(hp for _, hp, _ in reads)
    w('read hp (0 = untagged)', dict(hpc))
    nalt = collections.Counter(min(sum(s == 'A' for _, s in st), 4) for _, _, st in reads)
    w('reads by number of SNVs with ALT base (4 = >=4)', dict(sorted(nalt.items())))
    # --- alt-alt links
    relc = collections.Counter(); relc_far = collections.Counter(); combos = collections.Counter(); rr = collections.Counter()
    tri = collections.Counter()
    for c, hp, st in reads:
        alts = [p for p, s in st if s == 'A']
        if len(alts) < 2: continue
        k = '>=3' if len(alts) >= 3 else '2'
        labs = sorted({name(S[(c, p)]['lab']) for p in alts})
        combos[(k, ' | '.join(labs))] += 1
        rs = set()
        for a, b in itertools.combinations(alts, 2):
            r_ = rel(S[(c, a)]['lab'], S[(c, b)]['lab']); relc[(k, r_)] += 1
            if abs(a - b) > 1000: relc_far[(k, r_)] += 1
            rs.add(r_)
        rr[(k, ' '.join(sorted(rs)))] += 1
        nl = {S[(c, p)]['lab'] for p in alts if S[(c, p)]['lab'] is not None}
        tri[(k, f'{len(nl)} distinct labels')] += 1
    w('# reads with ALT at >=2 SNVs: relation set per read (pairs of ALT SNVs on the read)')
    for (k, r_), n in sorted(rr.items(), key=lambda x: (x[0][0], -x[1])): w(f'alt{k}', r_, n)
    w('# ALT-ALT SNV pairs on reads (read-pair incidences; far = >1 kb apart)')
    for (k, r_), n in sorted(relc.items()): w(f'alt{k}', r_, n, 'far', relc_far[(k, r_)])
    w('# distinct tree labels among ALT SNVs of the read')
    for (k, r_), n in sorted(tri.items()): w(f'alt{k}', r_, n)
    w('# top label combinations of ALT SNVs (reads)')
    for (k, cmb), n in combos.most_common(25): w(f'alt{k}', cmb, n)
    # --- ordering evidence: read on hap h with ALT at A and REF at B, B on hap h, both tree-labelled, labels differ
    ev = collections.Counter(); ev_reads = collections.Counter(); pairs_ev = collections.defaultdict(collections.Counter)
    for c, hp, st in reads:
        alts = [p for p, s in st if s == 'A']
        if not alts: continue
        h = str(hp) if hp else None
        if h is None:
            hs = {hap[(c, p)] for p in alts if hap.get((c, p))}
            if len(hs) == 1: h = hs.pop()
        if h is None: continue
        kinds = set()
        for a in alts:
            la = S[(c, a)]['lab']
            for b, s in st:
                if s != 'R' or hap.get((c, b)) != h: continue
                lb = S[(c, b)]['lab']
                r_ = rel(la, lb)
                if r_ == 'nested': r_ = 'nested: alt ancestor, ref descendant (consistent)' if lb < la else 'nested: alt descendant, ref ancestor (inconsistent)'
                elif r_ == 'same': r_ = 'same label (inconsistent/noise)'
                elif r_ == 'sibling': r_ = 'sibling: alt one, ref other (consistent)'
                ev[r_] += 1; kinds.add(r_)
                if la is not None and lb is not None and la != lb:
                    pairs_ev[(c, min(a, b), max(a, b))][(a, 'A', b, 'R')] += 1
        for k in kinds: ev_reads[k] += 1
    w('# ALT-at-A + REF-at-B on the same hap (read-pair incidences | reads with >=1)')
    for k, n in ev.most_common(): w(k, n, ev_reads[k])
    # sibling proof: labelled sibling pairs with both A-only and B-only reads
    sib = both = 0; desc = 0
    for (c, a, b), cnt in pairs_ev.items():
        la, lb = S[(c, a)]['lab'], S[(c, b)]['lab']
        r_ = rel(la, lb)
        dirs = {(x[0]) for x in cnt}
        if r_ == 'sibling':
            sib += 1; both += len(dirs) == 2
        if r_ == 'nested': desc += 1
    w('labelled SNV pairs with ordering reads', len(pairs_ev), 'nested pairs', desc, 'sibling pairs', sib, 'sibling pairs seen both directions', both)
    # concordance of close same-hap SNVs (<=1 kb): do the same reads carry both?
    conc = collections.Counter()
    for c, hp, st in reads:
        for (a, sa), (b, sb) in zip(st, st[1:]):
            if b - a <= 1000 and sa in 'AR' and sb in 'AR' and hap.get((c, a)) and hap.get((c, a)) == hap.get((c, b)):
                conc['AA' if sa == sb == 'A' else 'RR' if sa == sb == 'R' else 'mixed'] += 1
    w('# adjacent same-hap SNVs <=1 kb apart: read states', dict(conc))
    # per-SNV labelled pair relation (any read spans both, not alt-based): how many SNVs gain a cross-label neighbour
    span_rel = collections.Counter()
    for c, hp, st in reads:
        ps = [p for p, _ in st]
        for a, b in itertools.combinations(ps, 2):
            if hap.get((c, a)) and hap.get((c, a)) == hap.get((c, b)):
                span_rel[rel(S[(c, a)]['lab'], S[(c, b)]['lab'])] += 1
    w('# read-pair spans of same-hap SNV pairs by relation', dict(span_rel))
    w('')
O.close()
