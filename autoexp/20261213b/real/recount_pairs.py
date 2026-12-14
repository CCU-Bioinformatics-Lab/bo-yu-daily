"""Real-data probe (autoexp 20261213b/real): recount same-HP HG008 ONT SNV pairs using only reads haplotagged to the
pair's HP (the 11-15 pairs.tsv counted all reads, so other-HP reads appear as RR). HP tagging = build_input.py (11-13):
>= 2 phased germline het SNVs of HG008-N within +-20 kb, >= 70% agree, MAPQ >= 20, no secondary/supplementary/dup.
A read counts for a pair if both sites give ref/alt, and its HP call at site1 or site2 equals the pair HP while neither
equals the other HP. Output: mutation_i mutation_j hap n11 n10 n01 n00 (i = snv1; AA->11, AR->10, RA->01, RR->00).
usage: python3 recount_pairs.py OUT.tsv [--jobs 20]"""
import sys, csv, collections as co, argparse
from multiprocessing import Pool
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild')
import pysam
from build_input import hets, FULL, BAM, WIN, MIN_INF, AGREE, MAPQ

PAIRS = '/bip8_disk/boyu114/main_work/lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/pairs.tsv'


def calls(m):
    c, pos, ref, alt = m.rsplit('_', 3); pos = int(pos)
    bam, vcf = pysam.AlignmentFile(BAM), pysam.VariantFile(FULL)
    h = hets(vcf, c, pos - 1 - WIN, pos + WIN); out = {}
    for rd in bam.fetch(c, pos - 1, pos):
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < MAPQ:
            continue
        seq, base, v1, v2 = rd.query_sequence, None, 0, 0
        for q, r in rd.get_aligned_pairs(matches_only=True):
            if r == pos - 1: base = seq[q]
            elif r in h:
                b = seq[q]; v1 += b == h[r][0]; v2 += b == h[r][1]
        if base not in (ref, alt): continue
        tot = v1 + v2
        hp = ('HP1' if v1 / tot >= AGREE else 'HP2' if v2 / tot >= AGREE else 'U') if tot >= MIN_INF else 'U'
        out[rd.query_name] = ('A' if base == alt else 'R', hp)
    return m, out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('--jobs', type=int, default=20); a = ap.parse_args()
    same = [r for r in csv.DictReader(open(PAIRS), delimiter='\t') if r['hp1'] == r['hp2'] and r['hp1'] in ('HP1', 'HP2')]
    need = sorted({r['snv1'] for r in same} | {r['snv2'] for r in same})
    print(f'same-HP pairs {len(same)}; SNVs {len(need)}', flush=True)
    with Pool(a.jobs) as p: got = dict(p.imap_unordered(calls, need, chunksize=4))
    with open(a.out, 'w') as f:
        f.write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n')
        for r in same:
            H = r['hp1']; o = 'HP2' if H == 'HP1' else 'HP1'; x, y = got[r['snv1']], got[r['snv2']]; c = co.Counter()
            for n in x.keys() & y.keys():
                hs = {x[n][1], y[n][1]}
                if H in hs and o not in hs: c[x[n][0] + y[n][0]] += 1
            if sum(c.values()):
                f.write(f"{r['snv1']}\t{r['snv2']}\t{H}\t{c['AA']}\t{c['AR']}\t{c['RA']}\t{c['RR']}\n")


if __name__ == '__main__':
    main()
