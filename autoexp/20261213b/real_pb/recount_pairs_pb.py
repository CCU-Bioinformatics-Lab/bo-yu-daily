"""R4 (autoexp 20261213b/real_pb): HP-aware same-read pair counts for HG008 PacBio HiFi SNVs (11-14 PacBio input).
Same haplotag rule as real/recount_pairs.py (= build_input.py 11-13: >= 2 phased germline het SNVs of HG008-N within
+-20 kb, >= 70% agree, MAPQ >= 20, no secondary/supplementary/dup); only the BAM differs (PacBio HG008.bam, 116x).
Candidate pairs: the ONT run took them from the 11-15 ONT pairs.tsv; there is no PacBio pairs table, so here every pair
of SNVs with the same snv_hp (HP1/HP2) that share >= 1 read is a candidate. A read counts for a pair if both sites give
ref/alt and its HP call at site1 or site2 equals the pair HP while neither equals the other HP (as ONT).
Output: mutation_i mutation_j hap n11 n10 n01 n00 (i = earlier SNV; AA->11, AR->10, RA->01, RR->00).
usage: python3 recount_pairs_pb.py OUT.tsv [--jobs 20]"""
import sys, csv, collections as co, argparse, itertools
from multiprocessing import Pool
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild')
import pysam
import build_input
from build_input import hets, FULL, WIN, MIN_INF, AGREE, MAPQ
BAM = '/big8_disk/yungjen114/data/HG008/PacBio/HG008.bam'
I = '/bip8_disk/boyu114/hg008_haploclone_pacbio/input/'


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
    rows = [r for r in csv.DictReader(open(I + 'data_hp.tsv'), delimiter='\t') if r['snv_hp'] in ('HP1', 'HP2')]
    hp = {r['mutation_id']: r['snv_hp'] for r in rows}
    need = list(hp)
    print(f'SNVs with HP {len(need)}', flush=True)
    with Pool(a.jobs) as p: got = dict(p.imap_unordered(calls, need, chunksize=4))
    key = lambda m: (m.rsplit('_', 3)[0], int(m.rsplit('_', 3)[1]))
    byread = co.defaultdict(list)
    for m, o in got.items():
        for n in o: byread[n].append(m)
    cand = set()
    for ms in byread.values():
        for x, y in itertools.combinations(sorted(set(ms), key=key), 2):
            if hp[x] == hp[y]: cand.add((x, y))
    print(f'same-HP candidate pairs {len(cand)}', flush=True)
    n = 0
    with open(a.out, 'w') as f:
        f.write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n')
        for s1, s2 in sorted(cand, key=lambda p: (key(p[0]), key(p[1]))):
            H = hp[s1]; o = 'HP2' if H == 'HP1' else 'HP1'; x, y = got[s1], got[s2]; c = co.Counter()
            for r in x.keys() & y.keys():
                hs = {x[r][1], y[r][1]}
                if H in hs and o not in hs: c[x[r][0] + y[r][0]] += 1
            if sum(c.values()):
                n += 1; f.write(f"{s1}\t{s2}\t{H}\t{c['AA']}\t{c['AR']}\t{c['RA']}\t{c['RR']}\n")
    print(f'pairs written {n}', flush=True)


if __name__ == '__main__':
    main()
