"""autoexp 20261215 line 2 step 1: per-read error of somatic indels / MNVs vs SNVs on real HG008 (from indel_scan.py).
usage: python3 indel_stats.py <scan_dir> PLATFORM [PLATFORM ...] > indel_stats.txt   (also writes <scan_dir>/per_variant.tsv)
Error estimates use tcn==2 heterozygous (0|1 or 1|0) records only, reads with germline-het HP (1 or 2):
  alt->ref = R / (A+R) on reads of the carrying hap;  ref->alt = A / (A+R) on reads of the other hap;
  nocall (strict) = O / (A+R+O) on all HP reads.
Pair check (b): on reads where a truncal-labelled SNV on hap h is alt, P(X = ref) for every other variant X
  carried on the same hap h (tcn==2), by X class.
Usable class: pooled alt->ref < 5% and ref->alt < 1% (thresholds from the task), per platform and call mode.
Pairs: distinct marker pairs covered by one read with both markers called A/R, and pairs with >=1 alt-alt read,
  SNV-only vs SNV + MNV + usable indel classes (all benchmark records kept by the scan, any tcn)."""
import sys, collections, itertools

import bisect
sd, plats = sys.argv[1], sys.argv[2:]
NOG = ('/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/'
       'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_nogermlinewithin50bp.bed')
BED = collections.defaultdict(list)
for l in open(NOG):
    f = l.split('\t'); BED[f[0]].append((int(f[1]), int(f[2])))


def in_nog(c, p0):
    iv = BED[c]; i = bisect.bisect_right(iv, (p0, 1 << 40)) - 1
    return i >= 0 and iv[i][0] <= p0 < iv[i][1]
GENOME_MB = 2792.558347   # HG008-T somatic smvar v0.4 GRCh38 _all.bed
V = {}
for l in open(f'{sd}/variants.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'vid': continue
    V[f[0]] = dict(chrom=f[1], type=f[5], L=int(f[6]), ctx=f[7], hap=int(f[10]),
                   tcn=int(f[11]) if f[11] not in ('.', 'None') else -1, label=f[12],
                   tract=int(f[9]), unit=f[8], nog=in_nog(f[1], int(f[2]) - 1))


def lcls(L): return '1' if L == 1 else '2-4' if L <= 4 else '5-20' if L <= 20 else '>20'


def cls(v):
    if v['type'] == 'snv': return 'SNV'
    if v['type'] == 'mnv': return 'MNV'
    if v['ctx'] == 'homopolymer':
        n = v['tract'] + (v['L'] if v['type'] == 'ins' else 0)
        return f"indel {lcls(v['L'])} hp{'4-6' if n <= 6 else '7-9' if n <= 9 else '10+'}"
    return f"indel {lcls(v['L'])} {v['ctx']}"


def cls2(v):   # coarser rows: del/ins by length
    if v['type'] in ('snv', 'mnv'): return None
    return f"{v['type']} {lcls(v['L'])}"


def pct(a, b): return f'{100 * a / b:5.1f}' if b else '   - '


nvar = collections.Counter(cls(v) for v in V.values())
print(f'scanned records: {len(V)}; by class: ' + ', '.join(f'{k}={n}' for k, n in sorted(nvar.items())))
pv_out = open(f'{sd}/per_variant.tsv', 'w')
pv_out.write('platform\tvid\tclass\tmode\tcarry_A\tcarry_R\tcarry_O\tother_A\tother_R\tother_O\n')
for plat in plats:
    # per variant, per mode (0 strict, 1 tol): [carry A,R,O, other A,R,O]
    cnt = collections.defaultdict(lambda: [[0] * 6, [0] * 6])
    pair = collections.defaultdict(lambda: [[0, 0], [0, 0]])    # X class -> mode -> [n, ref]
    covered = [set(), set()]; aa = [set(), set()]
    for l in open(f'{sd}/{plat}.reads.tsv'):
        f = l.rstrip('\n').split('\t'); c = f[1]; hp = int(f[5])
        calls = []
        for t in f[8].split(','):
            i, s, tl = t.split(':'); calls.append((f'{c}:{i}', s, tl))
        for vid, s, tl in calls:
            v = V[vid]
            if hp and v['tcn'] == 2:
                off = 0 if hp == v['hap'] else 3
                for m, x in enumerate((s, tl)): cnt[vid][m][off + 'ARO'.index(x)] += 1
        # pair check
        anchors = {V[vid]['hap'] for vid, s, tl in calls if V[vid]['label'] == 'truncal' and s == 'A' and V[vid]['tcn'] == 2}
        for vid, s, tl in calls:
            v = V[vid]
            if v['tcn'] != 2 or v['hap'] not in anchors: continue
            others = [a for a, s2, _ in calls if a != vid and V[a]['label'] == 'truncal' and s2 == 'A' and V[a]['hap'] == v['hap']]
            if not others: continue
            k = cls(v) if v['type'] != 'snv' else ('SNV truncal' if v['label'] == 'truncal' else 'SNV other')
            for m, x in enumerate((s, tl)):
                if x in 'AR': pair[k][m][0] += 1; pair[k][m][1] += x == 'R'
        # pairs (all records, any tcn)
        for m in (0, 1):
            called = sorted((vid, (s, tl)[m]) for vid, s, tl in calls if (s, tl)[m] in 'AR')
            for (a, x), (b, y) in itertools.combinations(called, 2):
                covered[m].add((a, b))
                if x == 'A' and y == 'A': aa[m].add((a, b))
    print(f'\n===== {plat} =====')
    # convention check
    sn = [cnt[k][0] for k in cnt if V[k]['type'] == 'snv']
    print(f'HP check (SNV, tcn2): alt share on carrying hap {pct(sum(x[0] for x in sn), sum(x[0] + x[1] for x in sn))}%, '
          f'on other hap {pct(sum(x[3] for x in sn), sum(x[3] + x[4] for x in sn))}%')
    rows = collections.defaultdict(lambda: [[0] * 7, [0] * 7])   # class -> mode -> [nvar, cA,cR,cO,oA,oR,oO]
    for vid, mm in cnt.items():
        v = V[vid]
        keys = [cls(v)] + ([cls2(v)] if cls2(v) else []) + (['SNV truncal-label'] if v['label'] == 'truncal' else [])
        if v['type'] not in ('snv', 'mnv'): keys.append('indel all')
        for k in keys:
            for m in (0, 1):
                rows[k][m][0] += 1
                for j in range(6): rows[k][m][j + 1] += mm[m][j]
        for m in (0, 1): pv_out.write(f"{plat}\t{vid}\t{cls(v)}\t{'strict' if m == 0 else 'tol'}\t" + '\t'.join(map(str, mm[m])) + '\n')
    print(f"{'class':28s} {'nvar':>5s} | strict: {'a>r%':>5s} {'r>a%':>5s} {'nocall%':>7s} | tol: {'a>r%':>5s} {'r>a%':>5s} | "
          f"pair(b) strict/tol ref|anchor-alt %  (n)")
    usable = {0: set(), 1: set()}
    order = sorted(rows, key=lambda k: (k.split()[0] != 'SNV', k.split()[0] != 'MNV', k))
    for k in order:
        out = []
        for m in (0, 1):
            r = rows[k][m]; ar, ra = (r[2] / (r[1] + r[2]) if r[1] + r[2] else 1), (r[4] / (r[4] + r[5]) if r[4] + r[5] else 1)
            if k.startswith('indel ') and k != 'indel all' and ar < 0.05 and ra < 0.01: usable[m].add(k)
            out.append((pct(r[2], r[1] + r[2]), pct(r[4], r[4] + r[5]), pct(r[3] + r[6], sum(r[1:7]))))
        pk = cls(dict(type='snv', label='truncal')) if False else k
        pr = pair.get('SNV truncal' if k == 'SNV truncal-label' else k)
        ps = f'{pct(pr[0][1], pr[0][0])}/{pct(pr[1][1], pr[1][0])} ({pr[1][0]})' if pr else ''
        print(f'{k:28s} {rows[k][0][0]:5d} | strict: {out[0][0]} {out[0][1]} {out[0][2]:>7s} | tol: {out[1][0]} {out[1][1]} | {ps}')
    snv = {vid for vid, v in V.items() if v['type'] == 'snv'}
    ind = {vid for vid, v in V.items() if v['type'] in ('del', 'ins')}
    # per-variant screen (uses truth hap; in a real sample the other-hap alt rate is observable with HP)
    def pv_ok(vid, m):
        x = cnt[vid][m]; nc, no = x[0] + x[1], x[3] + x[4]
        return nc >= 10 and no >= 10 and x[1] / nc <= 0.10 and x[3] / no <= 0.03
    for m in (0, 1):
        mode = 'strict' if m == 0 else 'tol'
        tst = [k for k in cnt if V[k]['label'] == 'truncal']
        print(f'[{mode}] per-variant screen (n>=10 each hap, a>r<=10%, r>a<=3%): truncal SNV pass '
              f'{pct(sum(pv_ok(k, m) for k in tst), len(tst))}% of {len(tst)}; indels by class:')
        bycl = collections.defaultdict(lambda: [0, 0])
        for k in cnt:
            if k in ind: bycl[cls(V[k])][0] += 1; bycl[cls(V[k])][1] += pv_ok(k, m)
        print('   ' + '; '.join(f'{c} {b}/{a}' for c, (a, b) in sorted(bycl.items())))
        sets = {
            'class rule (pooled a>r<5%, r>a<1%)': {k for k in ind if cls(V[k]) in usable[m]},
            'nonrep/TR-free indels in nogermline50': {k for k in ind if V[k]['ctx'] == 'nonrep' and V[k]['nog']},
            'per-variant screen pass (tcn2 only)': {k for k in ind if k in cnt and pv_ok(k, m)},
        }
        cs = sum(1 for a, b in covered[m] if a in snv and b in snv); xs = sum(1 for a, b in aa[m] if a in snv and b in snv)
        print(f'[{mode}] SNV {len(snv) / GENOME_MB:.2f}/Mb; all clean-record indels {len(ind) / GENOME_MB:.2f}/Mb; '
              f'SNV-only pairs covered {cs}, alt-alt {xs}')
        for name, st in sets.items():
            mk = snv | st
            ca = sum(1 for a, b in covered[m] if a in mk and b in mk); xa = sum(1 for a, b in aa[m] if a in mk and b in mk)
            print(f'[{mode}]   {name}: {len(st)} indels = {len(st) / GENOME_MB:.2f}/Mb (+{100 * len(st) / len(snv):.0f}% markers); '
                  f'pairs covered x{ca / max(cs, 1):.2f}, alt-alt pairs x{xa / max(xs, 1):.2f}')
pv_out.close()
