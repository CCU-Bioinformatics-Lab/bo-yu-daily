"""usage: python3 prepare.py   HG008 bulk -> haploclone input for each read set, draw and SNV list: $D/<set>/d<draw>/<list>/in/{data_hp,pairs,segments,label}.tsv"""
import collections, csv, os, random, subprocess, sys, zlib
from concurrent.futures import ProcessPoolExecutor
import pysam
SIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../2026-12-22_hg008_loss_signal'); sys.path.insert(0, SIG); import bulk
D = '/bip8_disk/boyu114/autoexp_runs/data/hg008_loss_run_20261222'; T = '/big8_disk/boyu114/benchmark_data/GIAB/HG008/bulk_somatic_tn'
VCF = {'PacBio': f'{T}/HKU_HiFi_ClairS-v0.4.1-SNV-INDEL_20241201/HG008_T_N-P_HiFi_GRCh38-GIABv3_ClairS', 'ONT': f'{T}/HKU_ONT_ClairS-v0.4.1-SNV-INDEL_20241201/HG008_T_N-D-N-P-merged_ONT_GRCh38-GIABv3_ClairS'}
CN = '/big8_disk/yungjen114/data/HG008/NIST/somatic-stvar-CNV_v0.6_20261006/GRCh38/GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed'
MAXG = 6; LOSS = ('chr7', 62909001, 74244000); N, STEP = 950, 25_000_000; t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def calls(s):
    v = set()
    for m in ('SS', 'SSRS'):
        q = subprocess.run(['bcftools', 'query', '-i', 'FILTER="PASS" && TYPE="snp"', '-f', '%CHROM\t%POS\t%REF\t%ALT\n', f'{VCF[s]}-{m}_v0.4.1_snv.vcf.gz'], capture_output=True, text=True, check=True).stdout
        v |= {(c, int(p), r, a) for c, p, r, a in (l.split('\t') for l in q.splitlines()) if len(r) == len(a) == 1}
    return v
def reads(j):   # one SNV in one BAM -> {read: (haplotype, 1 = alt / 0 = ref)}
    s, k = j; ch, p, r, al = k; het = bulk.hets(ch, p - 100000, p + 100000); het.pop(p, None); pos = sorted([*het, p]); o = {}
    with pysam.AlignmentFile(bulk.BAM[s]) as bam:
        for rd in bulk.reads(bam, ch, p, p):
            b = bulk.bases(rd, pos)
            if b.get(p) in (r, al): o[rd.query_name] = (bulk.hap(b, het, p), int(b[p] == al))
    return o
def write(name, draw, lst, snv, R, seg, keep, cnm, kind):
    I = f'{D}/{name}/d{draw}/{lst}/in'; os.makedirs(I, exist_ok=True); W = lambda f: csv.writer(open(f'{I}/{f}', 'w'), delimiter='\t', lineterminator='\n'); H = {}; X = {}
    d = W('data_hp.tsv'); d.writerow('mutation_id sample_id ref_counts alt_counts major_cn minor_cn normal_cn tumour_content snv_hp cn_hp1 cn_hp2 ref_hp1 alt_hp1 ref_hp2 alt_hp2 ref_unphased alt_unphased cnm_hp1 cnm_hp2 segment_id'.split()); lab = W('label.tsv'); lab.writerow('mutation_id chrom pos ref alt kind segment own_alt own_all'.split())
    for k in sorted(snv):
        x = {q: v for q, v in R[k].items() if keep(q)}; c = collections.Counter(x.values()); a1, a2 = c[1, 1], c[2, 1]
        if a1 == a2: continue
        h = 1 if a1 > a2 else 2; a, n = c[h, 1], c[h, 1] + c[h, 0]; L = seg[k] == 'loss'
        if n < 5 and not (L and h == 2): continue
        i = f'{k[0]}_{k[1]}'; H[k], X[k] = (i, h), {q: v[1] for q, v in x.items() if v[0] == h}; cn2 = 0 if L else 1
        d.writerow([i, 'S1', sum(v for (_, y), v in c.items() if not y), sum(v for (_, y), v in c.items() if y), 1, cn2, 2, 1.0, f'HP{h}', 1, cn2, c[1, 0], a1, c[2, 0], a2, c[0, 0], c[0, 1], 1, f'{cnm:.4f}' if L else 1, seg[k]]); lab.writerow([i, *k, kind.get(k, 'none'), seg[k], a, n])
    p = W('pairs.tsv'); p.writerow('mutation_i mutation_j hap n11 n10 n01 n00'.split()); K = sorted(H); np = cut = 0; P = []
    for u, k in enumerate(K):
        for m in K[u + 1:]:
            if m[0] != k[0] or m[1] - k[1] > 100000: break
            if H[m][1] != H[k][1]: continue
            c = collections.Counter((X[k][q], X[m][q]) for q in X[k].keys() & X[m].keys())
            if c: P.append((k, m, [H[k][0], H[m][0], f'HP{H[k][1]}', c[1, 1], c[1, 0], c[0, 1], c[0, 0]]))
    par = {k: k for k in H}   # groups of linked SNVs; a group above MAXG is cut by position into runs of MAXG, pairs between runs are left out
    def root(x):
        while par[x] != x: x = par[x]
        return x
    for k, m, _ in P: par[root(m)] = root(k)
    G = collections.defaultdict(list); [G[root(k)].append(k) for k in K]; run = {k: (r, i // MAXG) for r, v in G.items() for i, k in enumerate(v)}
    for k, m, row in P:
        if run[k] == run[m]: p.writerow(row); np += 1
        else: cut += 1
    s = W('segments.tsv'); s.writerow('segment_id sample_id a_hp1 a_hp2 b_hp1 b_hp2 phi'.split()); [s.writerow([g, 'S1', *((1, 0, 1, 1, f'{cnm:.4f}') if g == 'loss' else (1, 1, 1, 1, 0))]) for g in sorted({seg[k] for k in H})]
    n = collections.Counter(kind.get(k, 'none') for k in H); return f'{name} d{draw} {lst}: {len(H)} SNVs {dict(n)}, {np} pairs ({cut} cut in groups above {MAXG}), trunk SNVs on the lost haplotype {sum(seg[k] == "loss" and H[k][1] == 2 and kind.get(k) == "3E4_only" for k in H)}, all SNVs there {sum(seg[k] == "loss" and H[k][1] == 2 for k in H)}'
if __name__ == '__main__':
    kind = {(x['chrom'], int(x['pos']), x['ref'], x['alt']): x['kind'] for x in t(f'{SIG}/tables/clone_sites.tsv')}; known = {k for k, v in kind.items() if v == '3E4_only' and k[0] == LOSS[0] and LOSS[1] <= k[1] <= LOSS[2]}
    iv = collections.defaultdict(list)
    for l in open(CN):
        x = l.rstrip('\n').split('\t')
        if x[4:6] == ['1', '1']: iv[x[0]].append((int(x[1]), int(x[2])))
    sh = collections.defaultdict(list)
    for x in t(f'{SIG}/tables/genome_share.tsv'):
        a, b = int(x['hap1']), int(x['hap2'])
        if a + b >= 50: sh[x['chrom'], int(x['start']) // STEP].append((a, b))
    ok = [w for w, v in sorted(sh.items()) if len(v) >= 10 and abs(sum(b for _, b in v) / sum(a + b for a, b in v) - .5) <= .03]; random.Random(1).shuffle(ok)
    S = {s: calls(s) for s in VCF}; in11 = lambda k: any(a < k[1] <= b for a, b in iv[k[0]]); inl = lambda k: k[0] == LOSS[0] and LOSS[1] <= k[1] <= LOSS[2]
    by = {s: collections.defaultdict(set) for s in S}
    for s in S:
        for k in S[s]:
            if in11(k) and not inl(k): by[s][k[0], k[1] // STEP].add(k)
    draw, i = [], 0   # the same windows for every read set, filled up to N PacBio SNVs
    for _ in range(3):
        w, n = [], 0
        while n < N: w.append(ok[i]); n += len(by['PacBio'][ok[i]]); i += 1
        draw.append(w)
    print('usable 25 Mb windows', len(ok), '| used', i)
    snv = {s: [set().union(*(by[s][w] for w in ws)) for ws in draw] for s in S}; loss = {s: {k for k in S[s] if inl(k)} for s in S}
    jobs = [(s, k) for s in S for k in sorted(set().union(*snv[s]) | loss[s] | known)]
    with ProcessPoolExecutor(30) as ex: res = dict(zip(jobs, ex.map(reads, jobs, chunksize=8)))
    c = collections.Counter()
    for x in t(f'{SIG}/tables/chr7_share.tsv'):
        if LOSS[1] <= int(x['start']) <= LOSS[2]: c[x['set'], 1] += int(x['hap1']); c[x['set'], 2] += int(x['hap2'])
    for name, s, keep in (('PacBio', 'PacBio', lambda q: True), ('PacBio40', 'PacBio', lambda q: zlib.crc32(q.encode()) % 1000 < 345), ('ONT', 'ONT', lambda q: True)):
        R = {k: v for (z, k), v in res.items() if z == s}
        for d in range(3):
            for lst in ('call', 'known'):
                use = snv[s][d] | loss[s] | (known if lst == 'known' else set()); print(write(name, d, lst, use, R, {k: 'loss' if inl(k) else f'{k[0]}_{k[1] // STEP}' for k in use}, keep, c[s, 2] / c[s, 1], kind))
