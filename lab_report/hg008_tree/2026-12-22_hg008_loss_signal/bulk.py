"""Read haplotypes and allele counts in the HG008 bulk BAMs. Read HP = alleles at assembly-phased germline het SNVs (>= 2 informative, >= 90% agree, tested site left out).
usage: python3 bulk.py share <out.tsv> <chrom:start-end ...>    reads per haplotype in 100 kb windows (one row per window and BAM)
       python3 bulk.py snv <sites.tsv> <out.tsv>                alt / ref reads per haplotype at SNVs (tsv with chrom pos ref alt)"""
import bisect, collections, csv, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import pysam
H = '/big8_disk/yungjen114/data/HG008'; BAM = {'PacBio': f'{H}/PacBio/HG008.bam', 'ONT': f'{H}/ONT/HG008.bam', 'UL': f'{H}/ONT_UL/HG008.bam', 'N-P': f'{H}/PacBio/HG008-N-P.bam'}
G = f'{H}/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_full_tumornormal.vcf.gz'
def hets(ch, a, b):   # position -> (hap1 base, hap2 base)
    q = subprocess.run(['bcftools', 'query', '-r', f'{ch}:{max(1, a)}-{b}', '-f', '%POS\t%REF\t%ALT[\t%GT]\n', G], capture_output=True, text=True).stdout; d = {}
    for l in q.splitlines():
        p, r, alt, gn = l.split('\t')[:4]; al = [r] + alt.split(',')
        if '|' not in gn: continue
        x, y = gn.split('|')
        if x == y or '.' in (x, y): continue
        x, y = al[int(x)], al[int(y)]
        if len(r) == len(x) == len(y) == 1: d[int(p)] = (x, y)
    return d
def bases(rd, pos):   # read bases at sorted 1-based reference positions
    out, ref, q, s, ql = {}, rd.reference_start + 1, 0, rd.query_sequence, rd.query_qualities; i = bisect.bisect_left(pos, ref)
    for op, n in rd.cigartuples:
        if op in (0, 7, 8):
            while i < len(pos) and pos[i] < ref + n:
                k = q + pos[i] - ref
                if ql is None or ql[k] >= 10: out[pos[i]] = s[k]
                i += 1
            ref += n; q += n
        elif op in (1, 4): q += n
        elif op in (2, 3):
            ref += n
            while i < len(pos) and pos[i] < ref: i += 1
        if i >= len(pos): break
    return out
def hap(b, het, skip=None):
    n = [0, 0]
    for p, x in b.items():
        if p != skip and p in het and x in het[p]: n[het[p].index(x)] += 1
    t = sum(n); return 0 if t < 2 or max(n) < .9 * t else 1 + (n[1] > n[0])
def reads(bam, ch, a, b):
    for rd in bam.fetch(ch, a - 1, b):
        if not (rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.is_qcfail or rd.mapping_quality < 20 or rd.query_sequence is None): yield rd
def share(j):
    s, ch, a, b = j; het = hets(ch, a, b); pos = sorted(het); c = collections.Counter()
    if len(pos) < 20: return [s, ch, a, b, len(pos), 0, 0, 0]
    with pysam.AlignmentFile(BAM[s]) as bam:
        for rd in reads(bam, ch, a, b): c[hap(bases(rd, pos), het)] += 1
    return [s, ch, a, b, len(pos), c[1], c[2], c[0]]
def snv(j):
    s, ch, p, r, al = j; het = hets(ch, p - 100000, p + 100000); het.pop(p, None); pos = sorted([*het, p]); c = collections.Counter()
    with pysam.AlignmentFile(BAM[s]) as bam:
        for rd in reads(bam, ch, p, p):
            b = bases(rd, pos)
            if p in b: c[hap(b, het, p), 'alt' if b[p] == al else 'ref' if b[p] == r else 'x'] += 1
    return [s, ch, p, r, al, *(c[h, k] for h in (1, 2, 0) for k in ('alt', 'ref'))]
if __name__ == '__main__':
    mode = sys.argv[1]; S = os.environ.get('SETS', 'PacBio ONT UL').split()
    if mode == 'share':
        jobs = []
        for r in sys.argv[3:]:
            ch, x = r.split(':'); a, b = map(int, x.split('-')); step = int(os.environ.get('STEP', 100000)); jobs += [(s, ch, i, i + 99999) for s in S for i in range(a, b - 99998, step)]
        f, head = share, 'set chrom start end n_het hap1 hap2 none'
    else: jobs = [(s, x['chrom'], int(x['pos']), x['ref'], x['alt']) for s in S for x in csv.DictReader(open(sys.argv[2]), delimiter='\t')]; f, head = snv, 'set chrom pos ref alt h1_alt h1_ref h2_alt h2_ref un_alt un_ref'
    with ProcessPoolExecutor(30) as ex, open(sys.argv[3 if mode == 'snv' else 2], 'w') as o:
        w = csv.writer(o, delimiter='\t', lineterminator='\n'); w.writerow(head.split()); [w.writerow(x) for x in ex.map(f, jobs, chunksize=4)]
