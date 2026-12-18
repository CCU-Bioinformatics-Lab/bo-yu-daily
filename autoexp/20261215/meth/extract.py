"""autoexp 20261215 meth line: per-read CpG methylation for reads covering clade-labelled somatic SNVs (HG008 bulk).
Read HP = vote of NIST HG008-N phased germline het SNPs on the read (same rule as eda/read_scan_all.py: MAPQ>=20,
>=2 informative hets, >=70% agree). Methylation: 5mC call prob >= 0.5 (ML >= 128) at reference CpGs.
Per read: all CpGs on the read; solo-WCGW CpGs (W-CG-W, no other CpG within +-35 bp, ref context); CpGs within +-2 kb of SNV.
usage: python3 extract.py <snv_table.tsv> <out_dir> <n_proc> <seed> PLATFORM [...]
out: <out_dir>/sites.tsv, <out_dir>/<PLATFORM>.meth.tsv"""
import sys, os, bisect, collections, random, pysam
from multiprocessing import Pool

tab, outd, nproc, seed, plats = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5:]
FULL = ('/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/'
        'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_full_tumornormal.vcf.gz')
BAM = '/big8_disk/yungjen114/data/HG008/{}/HG008.bam'
REF = ('/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/'
       'GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta')
ALL8 = ['2D6', '2E6', '3E4', 'SC14', 'SC24', 'SC28', 'SC6', 'SC9']
GROUPS = {'A': {'2D6', '2E6', 'SC14', 'SC24', 'SC28', 'SC6', 'SC9'}, 'B': {'2D6', '2E6', 'SC14', 'SC24', 'SC28', 'SC9'},
          'D': {'SC14', 'SC24', 'SC28', 'SC9'}, 'E': {'SC14', 'SC28'}, 'F': {'SC24', 'SC9'}, 'C': {'2D6', '2E6'}}
MAPQ, MIN_INF, AGREE, WIN, NTRUNC = 20, 2, 0.7, 2000, 600


def load_sites():
    rows = []; tr = []
    for l in open(tab):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'chrom': H = f; continue
        d = dict(zip(H, f))
        if len(d['ref']) != 1 or len(d['alt']) != 1: continue
        s = set(d['label'].split(','))
        if d['cls'] == 'truncal': tr.append(d); continue
        for g, S in GROUPS.items():
            if s == S: rows.append((g, d))
    random.Random(seed).shuffle(tr)
    rows += [('T', d) for d in tr[:NTRUNC]]
    return rows


def hets(c):
    out = {}
    for r in pysam.VariantFile(FULL).fetch(c):
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1: continue
        s = r.samples['HG008-N']; gt = s['GT']
        if not s.phased or gt is None or None in gt or sorted(gt) != [0, 1]: continue
        al = (r.ref, r.alts[0]); out[r.pos - 1] = (al[gt[0]], al[gt[1]])
    return out


def solo_set(seq, off):
    """seq = uppercase ref from 0-based offset off; return set of ref positions of C in solo-WCGW CpGs"""
    cg = [i for i in range(len(seq) - 1) if seq[i] == 'C' and seq[i + 1] == 'G']
    out = set()
    for k, i in enumerate(cg):
        if i < 36 or i + 37 > len(seq): continue
        if seq[i - 1] not in 'AT' or seq[i + 2] not in 'AT': continue
        if (k > 0 and i - cg[k - 1] <= 35) or (k + 1 < len(cg) and cg[k + 1] - i <= 35): continue
        out.add(i + off)
    return out


def work(job):
    plat, c, sites = job
    h = hets(c); hpos = sorted(h)
    b = pysam.AlignmentFile(BAM.format(plat)); fa = pysam.FastaFile(REF)
    lines = []
    for g, p0, ref, alt in sites:
        for rd in b.fetch(c, p0, p0 + 1):
            if rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < MAPQ: continue
            if rd.query_sequence is None: continue
            s, e = rd.reference_start, rd.reference_end
            ap = rd.get_aligned_pairs(matches_only=True)
            q2r = {q: r for q, r in ap}
            # SNV state
            st = 'O'
            r2q_snv = [q for q, r in ap if r == p0]
            if r2q_snv:
                base = rd.query_sequence[r2q_snv[0]]
                st = 'A' if base == alt else 'R' if base == ref else 'O'
            else:
                st = 'D'
            if st not in 'AR': continue
            hv = hpos[bisect.bisect_left(hpos, s):bisect.bisect_left(hpos, e)]
            v1 = v2 = 0
            if hv:
                hs = set(hv); qs = rd.query_sequence
                for q, r in ap:
                    if r in hs:
                        if qs[q] == h[r][0]: v1 += 1
                        elif qs[q] == h[r][1]: v2 += 1
            tot = v1 + v2
            hp = (1 if v1 / tot >= AGREE else 2 if v2 / tot >= AGREE else 0) if tot >= MIN_INF else 0
            mb = rd.modified_bases or {}
            calls = []
            for (bse, strand, mod), lst in mb.items():
                if mod != 'm': continue
                calls = lst
            lo = max(0, s - 40); seq = fa.fetch(c, lo, e + 40).upper()
            solo = solo_set(seq, lo)
            na = ma = ns = ms = nw = mw = 0
            for q, ml in calls:
                r = q2r.get(q)
                if r is None: continue
                cpos = r - 1 if rd.is_reverse else r
                if cpos - lo < 0 or cpos - lo + 1 >= len(seq) or seq[cpos - lo] != 'C' or seq[cpos - lo + 1] != 'G': continue
                m = 1 if ml >= 128 else 0
                na += 1; ma += m
                if cpos in solo: ns += 1; ms += m
                if abs(cpos - p0) <= WIN: nw += 1; mw += m
            lines.append(f"{g}\t{c}\t{p0 + 1}\t{rd.query_name}\t{int(rd.is_reverse)}\t{rd.query_length}\t{hp}\t{v1}\t{v2}\t{st}"
                         f"\t{na}\t{ma}\t{ns}\t{ms}\t{nw}\t{mw}\n")
    return plat, c, lines


if __name__ == '__main__':
    os.makedirs(outd, exist_ok=True)
    rows = load_sites()
    with open(f'{outd}/sites.tsv', 'w') as f:
        f.write('group\tchrom\tpos\tref\talt\tcls\tlabel\n')
        for g, d in rows: f.write(f"{g}\t{d['chrom']}\t{d['pos']}\t{d['ref']}\t{d['alt']}\t{d['cls']}\t{d['label']}\n")
    byc = collections.defaultdict(list)
    for g, d in rows: byc[d['chrom']].append((g, int(d['pos']) - 1, d['ref'], d['alt']))
    jobs = [(p, c, sorted(v, key=lambda x: x[1])) for p in plats for c, v in byc.items()]
    jobs.sort(key=lambda j: -len(j[2]))
    fh = {p: open(f'{outd}/{p}.meth.tsv', 'w') for p in plats}
    for f in fh.values():
        f.write('group\tchrom\tpos\tqname\trev\tqlen\thp\tv1\tv2\tstate\tn_all\tm_all\tn_solo\tm_solo\tn_win\tm_win\n')
    with Pool(nproc) as pool:
        for plat, c, lines in pool.imap_unordered(work, jobs):
            fh[plat].writelines(lines); fh[plat].flush(); print(plat, c, len(lines), flush=True)
    for f in fh.values(): f.close()
