"""G1 (autoexp 20261213b): per-read allele errors at germline het SNPs in HG008 1+1 regions, label-free.

Same rules as lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/build_input.py:
MAPQ >= 20, no base-quality filter (BQ recorded), primary/non-dup reads, a read gets HP1/HP2 when it covers
>= 2 phased HG008-N het SNVs within +-20 kb (target site EXCLUDED) and >= 70% agree.
Sites: biallelic single-base SNVs, HG008-N phased 0|1 / 1|0 and HG008-T same GT, inside NIST CNV v0.6 1+1.
Random sample of N sites (seed 1). Writes per-read rows (gz TSV) + per-site table.
Run from repo root: python3 autoexp/20261213b/g1/het_pileup.py OUT_PREFIX [--bam ...] [--n 20000] [--jobs 20]
"""
import argparse, bisect, collections as co, gzip, random, sys
from multiprocessing import Pool
import pysam

sys.path.insert(0, 'lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild')
from build_input import FULL, CNV, BAM, WIN, MIN_INF, AGREE, MAPQ, one_one, inside  # noqa: E402

REF = ('/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/'
       'GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta')
CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX']


def candidates(c, seg):
    """All qualifying het sites on chrom c; also positions of every VCF record for neighbour distance."""
    out, allpos = [], []
    for r in pysam.VariantFile(FULL).fetch(c):
        allpos.append(r.pos)
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1:
            continue
        n, t = r.samples['HG008-N'], r.samples['HG008-T']
        if not n.phased or n['GT'] is None or sorted(n['GT']) != [0, 1] or tuple(t['GT']) != tuple(n['GT']):
            continue
        if inside(seg, c, r.pos):
            out.append((c, r.pos, r.ref, r.alts[0], n['GT'][0]))  # gt0 = allele index on HP1
    allpos.sort()
    res = []
    for s in out:
        i = bisect.bisect_left(allpos, s[1])
        d = min([abs(allpos[j] - s[1]) for j in (i - 1, i + 1) if 0 <= j < len(allpos)] or [10**9])
        res.append(s + (d,))
    return res


def hets(vcf, c, lo, hi, skip):
    out = {}
    for r in vcf.fetch(c, max(0, lo), hi):
        if r.pos - 1 == skip or len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1:
            continue
        s = r.samples['HG008-N']
        gt = s['GT']
        if not s.phased or gt is None or sorted(gt) != [0, 1]:
            continue
        al = (r.ref, r.alts[0])
        out[r.pos - 1] = (al[gt[0]], al[gt[1]])
    return out


def homopolymer(fa, c, pos):
    """Longest run of identical bases immediately left or right of the site (site itself excluded)."""
    s = fa.fetch(c, pos - 1 - 12, pos + 12).upper()
    i = 12  # site index
    L = 1
    while L < 12 and s[i - 1 - L] == s[i - 1]:
        L += 1
    R = 1
    while R < 12 and s[i + 1 + R] == s[i + 1]:
        R += 1
    return max(L, R), s[i - 1:i + 2]


def work(site):
    c, pos, ref, alt, gt0, nd, bam_path = site
    bam, vcf, fa = pysam.AlignmentFile(bam_path), pysam.VariantFile(FULL), pysam.FastaFile(REF)
    h = hets(vcf, c, pos - 1 - WIN, pos + WIN, pos - 1)
    hp_len, tri = homopolymer(fa, c, pos)
    alt_hp = 'HP2' if gt0 == 0 else 'HP1'  # haplotype carrying ALT
    rows = []
    for rd in bam.fetch(c, pos - 1, pos):
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < MAPQ:
            continue
        seq, quals, base, bq, v1, v2 = rd.query_sequence, rd.query_qualities, 'del', -1, 0, 0
        for q, r in rd.get_aligned_pairs(matches_only=True):
            if r == pos - 1:
                base = seq[q]
                bq = quals[q] if quals is not None else -1
            elif r in h:
                b = seq[q]
                v1 += b == h[r][0]
                v2 += b == h[r][1]
        tot = v1 + v2
        if tot >= MIN_INF and v1 / tot >= AGREE:
            hp = 'HP1'
        elif tot >= MIN_INF and v2 / tot >= AGREE:
            hp = 'HP2'
        else:
            hp = 'unph'
        side = 'unph' if hp == 'unph' else ('altHP' if hp == alt_hp else 'refHP')
        cls = 'ref' if base == ref else 'alt' if base == alt else 'del' if base == 'del' else 'oth'
        agree = max(v1, v2) / tot if tot else 0
        rows.append(f'{side}\t{cls}\t{bq}\t{tot}\t{agree:.3f}\t{int(rd.is_reverse)}\t{rd.mapping_quality}')
    key = f'{c}\t{pos}\t{ref}\t{alt}\t{alt_hp}\t{nd}\t{hp_len}\t{tri}\t{len(h)}'
    return key, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--bam', default=BAM)
    ap.add_argument('--n', type=int, default=20000)
    ap.add_argument('--jobs', type=int, default=20)
    a = ap.parse_args()
    seg = one_one()
    with Pool(a.jobs) as pool:
        per = pool.starmap(candidates, [(c, seg) for c in CHROMS])
    allc = [s for p in per for s in p]
    print(f'qualifying het SNVs in 1+1: {len(allc)}', flush=True)
    random.seed(1)
    pick = sorted(random.sample(allc, min(a.n, len(allc))))
    sites = [s + (a.bam,) for s in pick]
    with Pool(a.jobs) as pool, gzip.open(a.out + '.reads.tsv.gz', 'wt') as fr, open(a.out + '.sites.tsv', 'w') as fs:
        fs.write('site\tchrom\tpos\tref\talt\talt_hp\tnearest_var_bp\thomopolymer\ttrinuc\tn_phase_hets\n')
        fr.write('site\tside\tallele\tbq\tn_inf\tagree\treverse\tmapq\n')
        for i, (key, rows) in enumerate(pool.imap(work, sites, chunksize=10)):
            fs.write(f'{i}\t{key}\n')
            for r in rows:
                fr.write(f'{i}\t{r}\n')
            if i % 2000 == 0:
                print(i, flush=True)
    print('done', flush=True)


if __name__ == '__main__':
    main()
