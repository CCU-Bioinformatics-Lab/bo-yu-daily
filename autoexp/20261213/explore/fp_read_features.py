"""autoexp 20261213 explore: read-level features of ClairS PASS FP vs TP SNVs in HG008 ONT, NIST 1+1, inside NIST bed.

Step 1 select sites (VAF-stratified, all FP + TP subsample), step 2 per-read features with pysam (tumour BAM),
plus normal-BAM alt counts. Output: per-site table (site-level summaries of alt vs ref reads).
Usage: python3 -I fp_read_features.py OUT.tsv [--jobs 12] [--seed 1]
"""
import argparse, bisect, collections as co, csv, gzip, random, statistics as st
from multiprocessing import Pool
import numpy as np
import pysam

CL = '/bip8_disk/boyu114/hg008_clairs_ont/out/output.vcf.gz'
BAM = '/big8_disk/yungjen114/data/HG008/ONT/HG008.bam'
NBAM = '/big8_disk/yungjen114/data/HG008/ONT/HG008-N-D.bam'
REF = ('/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/'
       'GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta')
NIST = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/'
TRUTH = NIST + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz'
BED = NIST + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed'
FULL = NIST + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_full_tumornormal.vcf.gz'
HP = '/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'
WIN, MIN_INF, AGREE = 20_000, 2, 0.7
LOC = 10        # +-bp for local mismatches / homopolymer
METH = 1000     # +-bp for read-level 5mC mean


def bed():
    seg = co.defaultdict(list)
    for l in open(BED):
        f = l.split('\t')
        seg[f[0]].append((int(f[1]), int(f[2])))
    for k in seg:
        seg[k].sort()
    return seg


def inside(seg, c, p):
    iv = seg.get(c, [])
    i = bisect.bisect_right([s for s, _ in iv], p - 1) - 1
    return i >= 0 and iv[i][0] <= p - 1 < iv[i][1]


def select(seed):
    hp = {}
    for r in csv.DictReader(open(HP), delimiter='\t'):
        if r['cn_hp1'] == '1' and r['cn_hp2'] == '1':
            hp[(r['chrom'], int(r['pos']))] = r
    truth = set()
    for l in gzip.open(TRUTH, 'rt'):
        if l[0] != '#':
            f = l.split('\t')
            truth.add((f[0], int(f[1]), f[3], f[4]))
    seg = bed()
    sites = []
    for l in gzip.open(CL, 'rt'):
        if l[0] == '#':
            continue
        f = l.split('\t')
        if f[6] != 'PASS' or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        k = (f[0], int(f[1]))
        if k not in hp or not inside(seg, *k):
            continue
        r = hp[k]
        alt = sum(int(r[x]) for x in ('alt_hp1', 'alt_hp2', 'alt_unphased'))
        ref = sum(int(r[x]) for x in ('ref_hp1', 'ref_hp2', 'ref_unphased'))
        vaf = alt / (alt + ref) if alt + ref else 0
        sites.append(dict(chrom=f[0], pos=k[1], ref=f[3], alt=f[4], qual=float(f[5]),
                          label='TP' if (f[0], k[1], f[3], f[4]) in truth else 'FP', vaf=vaf,
                          stratum='lt0.2' if vaf < 0.2 else '0.2-0.4' if vaf < 0.4 else 'ge0.4',
                          alt_hp1=int(r['alt_hp1']), alt_hp2=int(r['alt_hp2']), ref_hp1=int(r['ref_hp1']),
                          ref_hp2=int(r['ref_hp2']), alt_unph=int(r['alt_unphased'])))
    n = co.Counter((s['label'], s['stratum']) for s in sites)
    print('all 1+1 in bed:', dict(n), flush=True)
    rng = random.Random(seed)
    out = []
    for stt in ('lt0.2', '0.2-0.4', 'ge0.4'):
        fp = [s for s in sites if s['label'] == 'FP' and s['stratum'] == stt]
        tp = [s for s in sites if s['label'] == 'TP' and s['stratum'] == stt]
        k = min(len(tp), max(150, 2 * len(fp)))
        out += fp + rng.sample(tp, k)
    return out


def hets(vcf, c, lo, hi):
    out = {}
    for r in vcf.fetch(c, max(0, lo), hi):
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1:
            continue
        s = r.samples['HG008-N']
        gt = s['GT']
        if not s.phased or gt is None or sorted(gt) != [0, 1]:
            continue
        al = (r.ref, r.alts[0])
        out[r.pos - 1] = (al[gt[0]], al[gt[1]])
    return out


def hp_run(seq, i):
    """longest homopolymer touching position i (0-based in seq)"""
    best = 1
    for j in range(max(0, i - LOC), min(len(seq), i + LOC + 1)):
        k = j
        while k + 1 < len(seq) and seq[k + 1] == seq[j]:
            k += 1
        if j <= i + 1 and k >= i - 1:
            best = max(best, k - j + 1)
    return best


def mean(x):
    return st.mean(x) if x else float('nan')


def features(s):
    c, pos, ref, alt = s['chrom'], s['pos'], s['ref'], s['alt']
    p0 = pos - 1
    fa = pysam.FastaFile(REF)
    refseq = fa.fetch(c, p0 - 60, p0 + 61).upper()   # index 60 = site
    rwin = fa.fetch(c, p0 - METH - 2, p0 + METH + 2).upper()
    cpg = {p0 - METH - 2 + i for i in range(len(rwin) - 1) if rwin[i:i + 2] == 'CG'}
    h = hets(pysam.VariantFile(FULL), c, p0 - WIN, p0 + WIN + 1)
    hpos = np.array(sorted(h), dtype=np.int64)
    bam = pysam.AlignmentFile(BAM, reference_filename=REF)
    reads = {'alt': [], 'ref': []}
    for rd in bam.fetch(c, p0, p0 + 1):
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
            continue
        seq, quals = rd.query_sequence, rd.query_qualities
        if seq is None:
            continue
        arr = np.array([-1 if x is None else x for x in rd.get_reference_positions(full_length=True)], dtype=np.int64)
        w = np.nonzero(arr == p0)[0]
        if len(w) == 0:
            continue
        qsite = int(w[0])
        lo, hi = max(0, qsite - 3 * LOC), min(len(seq), qsite + 3 * LOC + 1)
        mm = ins = 0
        seen = 0
        for q in range(lo, hi):
            r = arr[q]
            if r < 0:
                if abs(q - qsite) <= LOC:
                    ins += 1
                continue
            if abs(r - p0) <= LOC:
                seen += 1
                if r != p0 and seq[q] != refseq[r - p0 + 60]:
                    mm += 1
        indel = (2 * LOC + 1 - seen) + ins
        b = seq[qsite]
        if b not in (ref, alt):
            continue
        v1 = v2 = 0
        if hpos.size:
            idx = np.nonzero(np.isin(arr, hpos))[0]
            for q in idx:
                hb = h[int(arr[q])]
                v1 += seq[q] == hb[0]
                v2 += seq[q] == hb[1]
        qlen = rd.infer_read_length() or len(seq)
        ct = rd.cigartuples
        sc = sum(n for op, n in ct if op == 4) + sum(n for op, n in ct if op == 5)
        # position along the original read (orientation-aware not needed for distance to nearest end)
        lead = ct[0][1] if ct[0][0] in (4, 5) and ct[0][0] == 5 else 0
        qpos_full = qsite + lead
        dist = min(qpos_full, qlen - 1 - qpos_full)
        tot = v1 + v2
        hpz = ('hp1' if v1 / tot >= AGREE else 'hp2' if v2 / tot >= AGREE else 'un') if tot >= MIN_INF else 'un'
        # 5mC: read-level mean probability over reference CpGs within +-METH
        mprob = []
        try:
            mb = rd.modified_bases
        except Exception:
            mb = None
        if mb:
            for key, lst in mb.items():
                if key[2] != 'm':
                    continue
                for q, pr in lst:
                    if abs(q - qsite) > METH + 500:
                        continue
                    r = int(arr[q])
                    if r < 0:
                        continue
                    # reverse-strand C of CpG maps to the G position: accept r or r-1 in cpg
                    if r in cpg or (r - 1) in cpg:
                        mprob.append((pr + 0.5) / 256)
        nm = rd.get_tag('NM') if rd.has_tag('NM') else float('nan')
        reads['alt' if b == alt else 'ref'].append(dict(
            fwd=0 if rd.is_reverse else 1, bq=quals[qsite] if quals is not None else float('nan'),
            bq_nb=mean([quals[q] for q in range(max(0, qsite - 3), min(len(seq), qsite + 4)) if q != qsite]) if quals is not None else float('nan'),
            dist=dist, relpos=min(qpos_full, qlen - 1 - qpos_full) / qlen, mapq=rd.mapping_quality, rlen=qlen,
            sclip=sc, sclip_any=int(sc > 100), loc_mm=mm, loc_indel=indel, div=nm / max(1, rd.query_alignment_length),
            sa=int(rd.has_tag('SA')), phased=int(hpz != 'un'), hp=hpz, meth=mean(mprob), nmeth=len(mprob)))
    # site-level
    out = dict(s)
    out['ref_hpoly'] = hp_run(refseq, 60)
    ctx = refseq[59:62]
    out['ctx'] = ctx
    out['cpg_site'] = int(refseq[60:62] == 'CG' or refseq[59:61] == 'CG')
    out['n_het_20kb'] = len(h)
    A, R = reads['alt'], reads['ref']
    out['n_alt_reads'], out['n_ref_reads'] = len(A), len(R)
    for f in ('fwd', 'bq', 'bq_nb', 'dist', 'relpos', 'mapq', 'rlen', 'sclip', 'sclip_any', 'loc_mm', 'loc_indel', 'div', 'sa',
              'phased', 'meth'):
        a = [x[f] for x in A if x[f] == x[f]]
        r = [x[f] for x in R if x[f] == x[f]]
        out['alt_' + f] = mean(a)
        out['ref_' + f] = mean(r)
        out['d_' + f] = out['alt_' + f] - out['ref_' + f] if a and r else float('nan')
    out['alt_mapq_lt20'] = mean([int(x['mapq'] < 20) for x in A])
    out['alt_min_dist'] = min([x['dist'] for x in A], default=float('nan'))
    # strand: alt reads on one strand only?
    out['alt_strand_imb'] = abs(out['alt_fwd'] - 0.5) if A else float('nan')
    # methylation of alt reads split by own hp vs ref reads on same hp
    for hpk in ('hp1', 'hp2'):
        a = [x['meth'] for x in A if x['hp'] == hpk and x['meth'] == x['meth']]
        r = [x['meth'] for x in R if x['hp'] == hpk and x['meth'] == x['meth']]
        out[f'meth_alt_{hpk}'], out[f'meth_ref_{hpk}'] = mean(a), mean(r)
    # normal BAM
    nb = pysam.AlignmentFile(NBAM, reference_filename=REF)
    na = nr = 0
    for col in nb.pileup(c, p0, p0 + 1, truncate=True, min_base_quality=0, stepper='nofilter', max_depth=100000):
        for pr in col.pileups:
            al = pr.alignment
            if pr.is_del or pr.is_refskip or al.is_secondary or al.is_supplementary or al.is_duplicate:
                continue
            b = al.query_sequence[pr.query_position]
            na += b == alt
            nr += b == ref
    out['n_norm_alt'], out['n_norm_ref'] = na, nr
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--jobs', type=int, default=12)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--limit', type=int, default=0)
    a = ap.parse_args()
    sites = select(a.seed)
    if a.limit:
        sites = sites[:a.limit // 2] + sites[-a.limit // 2:]
    print('selected:', dict(co.Counter((s['label'], s['stratum']) for s in sites)), flush=True)
    with Pool(a.jobs) as pool:
        res = pool.map(features, sites, chunksize=4)
    cols = list(res[0].keys())
    with open(a.out, 'w') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t')
        w.writeheader()
        for r in res:
            w.writerow(r)
    print('wrote', a.out, len(res), flush=True)


if __name__ == '__main__':
    main()
