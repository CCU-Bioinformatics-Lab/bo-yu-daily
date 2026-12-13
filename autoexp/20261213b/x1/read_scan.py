"""X1: for every primary MAPQ>=20 read whose aligned span covers >=2 SNVs of snv_table.tsv, record the base state
at each covered SNV (A = alt, R = ref, O = other, D = deletion/ref-skip) and the read's haplotype from HG008-N phased
germline hets inside the read (>=2 informative hets, >=70% agreement; same hap1/hap2 frame as the benchmark GT phase).
usage: python3 read_scan.py <snv_table.tsv> <out_dir> <n_proc> PLATFORM [PLATFORM ...]   (ONT ONT_UL PacBio)
out: <out_dir>/<PLATFORM>.reads.tsv  platform chrom start end hp v1 v2 n_span states(pos:state,...)"""
import sys, os, bisect, collections, pysam
from multiprocessing import Pool

tab, outd, nproc, plats = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:]
FULL = ('/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/'
        'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_full_tumornormal.vcf.gz')
BAM = '/big8_disk/yungjen114/data/HG008/{}/HG008.bam'
SNV = collections.defaultdict(dict)
for l in open(tab):
    f = l.split('\t')
    if f[0] == 'chrom': continue
    SNV[f[0]][int(f[1]) - 1] = (f[2], f[3])
MAPQ, MIN_INF, AGREE = 20, 2, 0.7


def hets(c):
    out = {}
    for r in pysam.VariantFile(FULL).fetch(c):
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1: continue
        s = r.samples['HG008-N']; gt = s['GT']
        if not s.phased or gt is None or None in gt or sorted(gt) != [0, 1]: continue
        al = (r.ref, r.alts[0]); out[r.pos - 1] = (al[gt[0]], al[gt[1]])
    return out


def bases_at(rd, targets):
    """targets: sorted ref positions inside the read's span -> {pos: base or 'D'}"""
    res = {}; t = 0; nt = len(targets)
    rp, qp = rd.reference_start, 0
    seq = rd.query_sequence
    for op, ln in rd.cigartuples:
        if t >= nt: break
        if op in (0, 7, 8):
            end = rp + ln
            while t < nt and targets[t] < end:
                if targets[t] >= rp: res[targets[t]] = seq[qp + targets[t] - rp]
                t += 1
            rp = end; qp += ln
        elif op in (2, 3):
            end = rp + ln
            while t < nt and targets[t] < end:
                if targets[t] >= rp: res[targets[t]] = 'D'
                t += 1
            rp = end
        elif op in (1, 4):
            qp += ln
    return res


def work(job):
    plat, c = job
    pos = sorted(SNV[c]); d = SNV[c]
    h = hets(c); hpos = sorted(h)
    b = pysam.AlignmentFile(BAM.format(plat))
    seen = set(); lines = []
    for p in pos:
        for rd in b.fetch(c, p, p + 1):
            if rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < MAPQ: continue
            k = (rd.query_name, rd.reference_start)
            if k in seen: continue
            seen.add(k)
            s, e = rd.reference_start, rd.reference_end
            i0, i1 = bisect.bisect_left(pos, s), bisect.bisect_left(pos, e)
            if i1 - i0 < 2 or rd.query_sequence is None: continue
            sv = pos[i0:i1]
            hv = hpos[bisect.bisect_left(hpos, s):bisect.bisect_left(hpos, e)]
            got = bases_at(rd, sorted(set(sv) | set(hv)))
            v1 = sum(got.get(x) == h[x][0] for x in hv); v2 = sum(got.get(x) == h[x][1] for x in hv)
            tot = v1 + v2
            hp = (1 if v1 / tot >= AGREE else 2 if v2 / tot >= AGREE else 0) if tot >= MIN_INF else 0
            st = []
            for x in sv:
                g = got.get(x); ref, alt = d[x]
                st.append(f"{x + 1}:{'A' if g == alt else 'R' if g == ref else 'D' if g == 'D' else 'O'}")
            lines.append(f"{plat}\t{c}\t{s}\t{e}\t{hp}\t{v1}\t{v2}\t{len(sv)}\t{','.join(st)}\n")
    return plat, c, lines


if __name__ == '__main__':
    os.makedirs(outd, exist_ok=True)
    chroms = [f'chr{i}' for i in range(1, 23)] + ['chrX']
    jobs = [(p, c) for p in plats for c in chroms if c in SNV]
    fh = {p: open(f'{outd}/{p}.reads.tsv', 'w') for p in plats}
    with Pool(nproc) as pool:
        for plat, c, lines in pool.imap_unordered(work, jobs):
            fh[plat].writelines(lines); fh[plat].flush()
            print(plat, c, len(lines), flush=True)
    for f in fh.values(): f.close()
