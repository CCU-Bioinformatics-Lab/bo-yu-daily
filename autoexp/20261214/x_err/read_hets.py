"""x_err (autoexp 20261214): per-read alleles at EVERY germline het SNP a read covers, HG008 1+1 regions.

Random 50 kb windows fully inside NIST CNV v0.6 1+1 segments (seed 1). A read is taken from the window
where its alignment STARTS (each read once). Primary, non-dup, any MAPQ (MAPQ recorded).
Het sites: biallelic SNVs, HG008-N phased 0|1/1|0, HG008-T same GT, inside 1+1; nearest other VCF record
distance recorded (filter later).
Output (gz TSV, one row per read): window, name, chrom, ref_start, ref_end, read_len, mapq, mean_bq, de, rev,
n_sites, then comma lists: pos, qpos (0-based along the full read incl. clips, 5'->3' of the read as sequenced),
code (1 = base matches HP1 allele, 2 = HP2 allele, 3 = other base, 0 = deletion), bq, alt_hp (1/2 = HP that
carries ALT), nd (nearest-variant distance, bp).
Run from repo root: python3 autoexp/20261214/x_err/read_hets.py OUT [--bam ...] [--n 1500] [--jobs 12]
"""
import argparse, bisect, collections as co, gzip, random, sys
from multiprocessing import Pool
import numpy as np
import pysam

sys.path.insert(0, 'lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild')
from build_input import FULL, BAM, one_one, inside  # noqa: E402

CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX']
W = 50_000


def hets(c, lo, hi, seg):
    out, allpos = [], []
    for r in pysam.VariantFile(FULL).fetch(c, max(0, lo - 1000), hi + 1000):
        allpos.append(r.pos - 1)
        if r.pos - 1 < lo or r.pos - 1 >= hi:
            continue
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1:
            continue
        n, t = r.samples['HG008-N'], r.samples['HG008-T']
        if not n.phased or n['GT'] is None or sorted(n['GT']) != [0, 1] or tuple(t['GT']) != tuple(n['GT']):
            continue
        if not inside(seg, c, r.pos):
            continue
        al = (r.ref, r.alts[0])
        out.append((r.pos - 1, al[n['GT'][0]], al[n['GT'][1]], 2 if n['GT'][0] == 0 else 1))
    allpos = sorted(set(allpos))
    res = []
    for p, a1, a2, ah in out:
        i = bisect.bisect_left(allpos, p)
        d = min([abs(allpos[j] - p) for j in (i - 1, i + 1) if 0 <= j < len(allpos)] or [10**6])
        res.append((p, a1, a2, ah, d))
    return res


def walk(rd, sites):
    """Map sorted het sites onto the read via CIGAR. Returns list of (site_idx, qpos_or_-1)."""
    out = []
    rpos, qpos = rd.reference_start, 0
    hard = rd.cigartuples[0][1] if rd.cigartuples[0][0] == 5 else 0
    j = bisect.bisect_left([s[0] for s in sites], rpos)
    for op, L in rd.cigartuples:
        if j >= len(sites):
            break
        if op in (0, 7, 8):
            while j < len(sites) and sites[j][0] < rpos + L:
                out.append((j, qpos + sites[j][0] - rpos))
                j += 1
            rpos += L
            qpos += L
        elif op in (2, 3):
            while j < len(sites) and sites[j][0] < rpos + L:
                out.append((j, -1))
                j += 1
            rpos += L
        elif op in (1, 4):
            qpos += L
    return out, hard


def work(job):
    c, w, bam_path, seg = job
    bam = pysam.AlignmentFile(bam_path)
    reads = []
    maxend = w + W
    for rd in bam.fetch(c, w, w + W):
        if rd.reference_start < w or rd.reference_start >= w + W:
            continue
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
            continue
        reads.append(rd)
        maxend = max(maxend, rd.reference_end)
    if not reads:
        return []
    sites = hets(c, w, maxend, seg)
    rows = []
    for rd in reads:
        hit, hard = walk(rd, sites)
        if not hit:
            continue
        seq, qual = rd.query_sequence, rd.query_qualities
        L = rd.infer_read_length()
        rev = rd.is_reverse
        P, Q, C, B, A, D = [], [], [], [], [], []
        for j, q in hit:
            p, a1, a2, ah, d = sites[j]
            if q < 0:
                code, bq = 0, -1
            else:
                b = seq[q]
                code = 1 if b == a1 else 2 if b == a2 else 3
                bq = qual[q] if qual is not None else -1
            fq = q + hard if q >= 0 else -1
            if fq >= 0 and rev:
                fq = L - 1 - fq  # position along the read as sequenced (5'->3')
            P.append(p); Q.append(fq); C.append(code); B.append(bq); A.append(ah); D.append(min(d, 999999))
        mbq = float(np.mean(qual)) if qual is not None else -1
        de = rd.get_tag('de') if rd.has_tag('de') else -1
        j = lambda x: ','.join(map(str, x))
        rows.append(f'{c}:{w}\t{rd.query_name}\t{c}\t{rd.reference_start}\t{rd.reference_end}\t{L}\t'
                    f'{rd.mapping_quality}\t{mbq:.2f}\t{de:.4f}\t{int(rev)}\t{len(P)}\t'
                    f'{j(P)}\t{j(Q)}\t{j(C)}\t{j(B)}\t{j(A)}\t{j(D)}')
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--bam', default=BAM)
    ap.add_argument('--n', type=int, default=1500)
    ap.add_argument('--jobs', type=int, default=12)
    a = ap.parse_args()
    seg = one_one()
    cand = []
    for c in CHROMS:
        for s, e in seg.get(c, []):
            for w in range(s, e - W, W):
                cand.append((c, w))
    print(f'1+1 50kb windows: {len(cand)}', flush=True)
    random.seed(1)
    pick = sorted(random.sample(cand, min(a.n, len(cand))))
    jobs = [(c, w, a.bam, seg) for c, w in pick]
    hdr = 'window\tname\tchrom\tstart\tend\tread_len\tmapq\tmean_bq\tde\trev\tn_sites\tpos\tqpos\tcode\tbq\talt_hp\tnd\n'
    with Pool(a.jobs) as pool, gzip.open(a.out + '.reads.tsv.gz', 'wt') as fo:
        fo.write(hdr)
        for i, rows in enumerate(pool.imap(work, jobs, chunksize=4)):
            for r in rows:
                fo.write(r + '\n')
            if i % 100 == 0:
                print(i, flush=True)
    print('done', flush=True)


if __name__ == '__main__':
    main()
