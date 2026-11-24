"""HG008 ONT reads around one truncal x L111 SNV pair (README §2): per read start, end, HP tag, base call at both SNVs.
Usage: python3 fetch_real.py > real_reads.tsv"""
import pysam
BAM = '/big8_disk/yungjen114/data/HG008/ONT/HG008.bam'
C, S1, S2 = 'chr3', (99466040, 'C', 'T'), (99470704, 'A', 'C')   # truncal, L111 (both HP1 in 11-13 data_hp)
print("read\tstart\tend\thp\tsnv1\tsnv2")
with pysam.AlignmentFile(BAM) as bam:
    for r in bam.fetch(C, S1[0] - 1, S2[0]):
        if r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        calls = []
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs(matches_only=True))
        for pos, ref, alt in (S1, S2):
            if not (r.reference_start < pos <= r.reference_end):
                calls.append("-"); continue
            q = pairs.get(pos - 1)
            if q is None:
                calls.append("D"); continue
            b = r.query_sequence[q]
            calls.append("A" if b == alt else "R" if b == ref else "O")
        hp = r.get_tag("HP") if r.has_tag("HP") else 0
        print(f"{r.query_name}\t{r.reference_start}\t{r.reference_end}\t{hp}\t{calls[0]}\t{calls[1]}")
