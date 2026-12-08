"""Attempt 44: count read co-occurrence for same-haplotype HG008 SNV pairs (1+1 regions, <= 30 kb).
Writes pairs.tsv (mutation_i, mutation_j, hap, n11, n10, n01, n00), segments.tsv and data_hp_seg.tsv."""
import csv, bisect, collections, sys, pysam
D = '/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real'
rows = list(csv.DictReader(open(f'{D}/data_hp.tsv'), delimiter='\t'))
snvs = collections.defaultdict(list)
for r in rows:
    if r['snv_hp'] == 'NA' or r['cn_hp1'] != '1' or r['cn_hp2'] != '1': continue
    c, p = r['mutation_id'].split(':'); snvs[c].append((int(p), r['snv_hp'], r['mutation_id']))
alt = {}
for r in csv.DictReader(open('lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'), delimiter='\t'):
    pass
# alt bases from the NIST/ClairS table are not in data_hp; infer alt as the most common non-ref base at the site
bam = pysam.AlignmentFile('/big8_disk/yungjen114/data/HG008/ONT/HG008.bam')
fa = pysam.FastaFile([f for f in __import__('glob').glob('/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/*.fa*') if f.endswith(('.fa', '.fasta', '.fa.gz', '.fna'))][0])
out = []
def bases(read, positions):
    if read.is_secondary or read.is_supplementary or read.query_sequence is None or read.query_qualities is None:
        return {}
    ap = dict((rp, qp) for qp, rp in read.get_aligned_pairs(matches_only=True) if rp in positions)
    res = {}
    for pos in positions:
        qp = ap.get(pos)
        if qp is not None and read.query_qualities[qp] >= 10: res[pos] = read.query_sequence[qp]
    return res
altbase = {}
for c, L in snvs.items():
    L.sort(); pos = [x[0] for x in L]
    for i, (p, hp, m) in enumerate(L):
        j = bisect.bisect_right(pos, p + 30000)
        for k in range(i + 1, j):
            q, hq, mq = L[k]
            if hq != hp: continue
            cnt = collections.Counter(); site = {}
            for read in bam.fetch(c, p - 1, p):
                if read.mapping_quality < 20 or read.reference_end is None or read.reference_end < q: continue
                b = bases(read, {p - 1, q - 1})
                if len(b) == 2: cnt[(b[p - 1], b[q - 1])] += 1
            for pp in (p, q):
                if (c, pp) not in altbase:
                    refb = fa.fetch(c, pp - 1, pp).upper()
                    obs = collections.Counter()
                    for read in bam.fetch(c, pp - 1, pp):
                        bb = bases(read, {pp - 1}).get(pp - 1)
                        if bb and bb != refb: obs[bb] += 1
                    altbase[(c, pp)] = (refb, obs.most_common(1)[0][0] if obs else None)
            (ri, ai), (rj, aj) = altbase[(c, p)], altbase[(c, q)]
            n = collections.Counter()
            for (bi, bj), v in cnt.items():
                si = '1' if bi == ai else ('0' if bi == ri else None); sj = '1' if bj == aj else ('0' if bj == rj else None)
                if si and sj: n[si + sj] += v
            out.append((m, mq, hp, n['11'], n['10'], n['01'], n['00']))
with open(f'{D}/pairs.tsv', 'w') as fh:
    fh.write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n')
    for o in out: fh.write('\t'.join(map(str, o)) + '\n')
with open(f'{D}/segments.tsv', 'w') as fh:
    fh.write('segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\ns1\tp23\t1\t1\t1\t1\t0\n')
cols = list(rows[0].keys()) + ['segment_id']
with open(f'{D}/data_hp_seg.tsv', 'w') as fh:
    fh.write('\t'.join(cols) + '\n')
    for r in rows: fh.write('\t'.join(list(r.values()) + ['s1']) + '\n')
print('pairs', len(out), 'with any read', sum(1 for o in out if sum(o[3:]) > 0))
