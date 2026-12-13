"""P3: per-read observations at the HG008 ONT lab-set SNVs (same read filters + haplotag rule as 11-13 build_input.py),
keeping the base quality at the SNV site so masking can be applied later. Output TSV.gz: mutation_id read base(A/R) hp bq
usage: python3 pileup.py IN_DATA_HP.tsv OUT.tsv.gz [--jobs 20] [--bam ...]"""
import sys, csv, gzip, argparse
from multiprocessing import Pool
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild')
import pysam
from build_input import hets, FULL, BAM, WIN, MIN_INF, AGREE, MAPQ


def obs(arg):
    m, bamp = arg
    c, pos, ref, alt = m.rsplit('_', 3); pos = int(pos)
    bam, vcf = pysam.AlignmentFile(bamp), pysam.VariantFile(FULL)
    h = hets(vcf, c, pos - 1 - WIN, pos + WIN); out = []
    for rd in bam.fetch(c, pos - 1, pos):
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < MAPQ:
            continue
        seq, qual, base, bq, v1, v2 = rd.query_sequence, rd.query_qualities, None, None, 0, 0
        for q, r in rd.get_aligned_pairs(matches_only=True):
            if r == pos - 1: base = seq[q]; bq = qual[q] if qual is not None else -1
            elif r in h and abs(r - (pos - 1)) <= WIN:
                b = seq[q]; v1 += b == h[r][0]; v2 += b == h[r][1]
        if base not in (ref, alt): continue
        tot = v1 + v2
        hp = ('1' if v1 / tot >= AGREE else '2' if v2 / tot >= AGREE else 'U') if tot >= MIN_INF else 'U'
        out.append((rd.query_name, 'A' if base == alt else 'R', hp, bq))
    return m, out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('out')
    ap.add_argument('--jobs', type=int, default=20); ap.add_argument('--bam', default=BAM); a = ap.parse_args()
    ids = [r['mutation_id'] for r in csv.DictReader(open(a.inp), delimiter='\t')]
    with Pool(a.jobs) as p, gzip.open(a.out, 'wt') as f:
        f.write('mutation_id\tread\tbase\thp\tbq\n')
        for m, out in p.imap_unordered(obs, [(m, a.bam) for m in ids], chunksize=4):
            for r in out: f.write(f'{m}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n')
    print('done', len(ids))


if __name__ == '__main__':
    main()
