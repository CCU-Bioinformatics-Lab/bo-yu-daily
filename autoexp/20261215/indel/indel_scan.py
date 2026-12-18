"""autoexp 20261215 line 2 step 1: per-read alt/ref calls at HG008 somatic SNVs, MNVs and indels (real long reads).
Keeps benchmark records with HG008-N GT 0|0 and HG008-T GT in {1|0, 0|1, 1|., .|1} and a single ALT
(14,388 of the somatic records; multi-allelic / germline-overlapping records are skipped).
usage: python3 indel_scan.py <out_dir> <n_proc> PLATFORM [PLATFORM ...]
out: <out_dir>/variants.tsv  vid chrom pos ref alt type L ctx unit tract carry_hap tcn label
     <out_dir>/<PLATFORM>.reads.tsv  platform chrom start end qlen hp v1 v2 calls(vid:strict:tol,...)
Per-read call (strict / tolerant), read must span the window = repeat tract +-5 bp with >=10 bp margin:
  SNV/MNV: A if all bases = alt, R if all = ref, else O (strict = tolerant).
  indel: events of the same type (D or I) inside the window.
    strict: A if an event has length == L, R if no same-type event, else O.
    tolerant: A if an event has |len - L| <= tol (tol = 1 if L <= 20 else ceil(0.1 L)), else R."""
import sys, os, bisect, math, collections, pysam
from multiprocessing import Pool

outd, nproc, plats = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
D = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/'
SOM = D + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz'
FULL = D + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_full_tumornormal.vcf.gz'
REF = ('/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/'
       'GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta')
SNVTAB = '/bip8_disk/boyu114/main_work/autoexp/20261215/eda/snv_table.tsv'
BAM = '/big8_disk/yungjen114/data/HG008/{}/HG008.bam'
MAPQ, MIN_INF, AGREE, FLANK, MARGIN = 20, 2, 0.7, 5, 10
CHROMS = os.environ.get('CHROMS', '').split() or [f'chr{i}' for i in range(1, 23)] + ['chrX']


def period(s):
    for u in range(1, len(s) + 1):
        if len(s) % u == 0 and s[:u] * (len(s) // u) == s: return s[:u]
    return s


def load_variants():
    lab = {}
    for l in open(SNVTAB):
        f = l.rstrip('\n').split('\t')
        if f[0] != 'chrom': lab[(f[0], int(f[1]), f[2], f[3])] = f[9] or 'unlab'
    fa = pysam.FastaFile(REF); out = collections.defaultdict(list)
    for r in pysam.VariantFile(SOM):
        if r.chrom not in CHROMS or len(r.alts or ()) != 1: continue
        n = r.samples['HG008-N']['GT']; t = r.samples['HG008-T']['GT']
        if tuple(n) != (0, 0): continue
        if t in ((1, 0), (1, None)): hap = 1
        elif t in ((0, 1), (None, 1)): hap = 2
        else: continue
        tcn = r.samples['HG008-T']['TCN']; tcn = tcn[0] if isinstance(tcn, tuple) else tcn
        ref, alt = r.ref, r.alts[0]; p0 = r.pos - 1
        if len(ref) == len(alt):
            typ = 'snv' if len(ref) == 1 else 'mnv'; L = len(ref); ctx, unit, tract = '.', '.', 0
            ws, we = p0, p0 + L
        else:
            if ref[0] != alt[0] or (len(ref) > 1 and len(alt) > 1): continue   # complex: skip
            typ = 'del' if len(ref) > len(alt) else 'ins'
            s = ref[1:] if typ == 'del' else alt[1:]; L = len(s); unit = period(s); u = len(unit)
            seq = fa.fetch(r.chrom, max(0, p0 - 2000), p0 + 2001 + L); off = p0 + 1 - max(0, p0 - 2000)
            k = 0
            while off + k < len(seq) and seq[off + k] == unit[k % u]: k += 1
            j = 0
            while off - 1 - j >= 0 and seq[off - 1 - j] == unit[(-1 - j) % u]: j += 1
            tract = k + j
            longer = (tract if typ == 'del' else tract + L) / u
            ctx = 'homopolymer' if u == 1 and longer >= 4 else 'TR' if u >= 2 and longer >= 3 else 'nonrep'
            ws, we = p0 + 1 - j - FLANK, p0 + 1 + max(k, L if typ == 'del' else 0) + FLANK
        out[r.chrom].append(dict(chrom=r.chrom, pos=r.pos, ref=ref, alt=alt, type=typ, L=L, ctx=ctx, unit=unit,
                                 tract=tract, hap=hap, tcn=tcn, ws=ws, we=we,
                                 label=lab.get((r.chrom, r.pos, ref, alt), '.') if typ == 'snv' else '.'))
    for c in out: out[c].sort(key=lambda v: v['ws'])
    return out


def hets(c):
    out = {}
    for r in pysam.VariantFile(FULL).fetch(c):
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1: continue
        s = r.samples['HG008-N']; gt = s['GT']
        if not s.phased or gt is None or None in gt or sorted(gt) != [0, 1]: continue
        al = (r.ref, r.alts[0]); out[r.pos - 1] = (al[gt[0]], al[gt[1]])
    return out


def bases_at(rd, targets):
    res = {}; t = 0; nt = len(targets); rp, qp = rd.reference_start, 0; seq = rd.query_sequence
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


def events(rd):
    ev = []; rp = rd.reference_start
    for op, ln in rd.cigartuples:
        if op in (0, 7, 8, 3): rp += ln
        elif op == 2: ev.append((rp, 'D', ln)); rp += ln
        elif op == 1: ev.append((rp, 'I', ln))
    return ev


def call_indel(v, ev, evpos):
    want = 'D' if v['type'] == 'del' else 'I'; L = v['L']; tol = 1 if L <= 20 else math.ceil(0.1 * L)
    sz = [e[2] for e in ev[bisect.bisect_left(evpos, v['ws']):bisect.bisect_right(evpos, v['we'])] if e[1] == want]
    strict = 'A' if L in sz else 'R' if not sz else 'O'
    tolc = 'A' if any(abs(s - L) <= tol for s in sz) else 'R'
    return strict, tolc


def work(job):
    plat, c, vs = job
    wss = [v['ws'] for v in vs]; maxlen = max(v['we'] - v['ws'] for v in vs)
    h = hets(c); hpos = sorted(h)
    b = pysam.AlignmentFile(BAM.format(plat)); seen = set(); lines = []
    for v in vs:
        for rd in b.fetch(c, v['ws'], v['we']):
            if rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < MAPQ: continue
            k = (rd.query_name, rd.reference_start)
            if k in seen: continue
            seen.add(k)
            if rd.query_sequence is None: continue
            s, e = rd.reference_start, rd.reference_end
            cand = [i for i in range(bisect.bisect_left(wss, s - maxlen), bisect.bisect_left(wss, e))
                    if vs[i]['ws'] - MARGIN >= s and vs[i]['we'] + MARGIN <= e]
            if not cand: continue
            hv = hpos[bisect.bisect_left(hpos, s):bisect.bisect_left(hpos, e)]
            tg = set(hv)
            for i in cand:
                if vs[i]['type'] in ('snv', 'mnv'): tg.update(range(vs[i]['pos'] - 1, vs[i]['pos'] - 1 + vs[i]['L']))
            got = bases_at(rd, sorted(tg))
            v1 = sum(got.get(x) == h[x][0] for x in hv); v2 = sum(got.get(x) == h[x][1] for x in hv); tot = v1 + v2
            hp = (1 if v1 / tot >= AGREE else 2 if v2 / tot >= AGREE else 0) if tot >= MIN_INF else 0
            ev = events(rd); evpos = [x[0] for x in ev]; st = []
            for i in cand:
                w = vs[i]
                if w['type'] in ('snv', 'mnv'):
                    bs = ''.join(got.get(x, 'N') for x in range(w['pos'] - 1, w['pos'] - 1 + w['L']))
                    cl = 'A' if bs == w['alt'] else 'R' if bs == w['ref'] else 'O'; st.append(f'{i}:{cl}:{cl}')
                else:
                    a, t = call_indel(w, ev, evpos); st.append(f'{i}:{a}:{t}')
            lines.append(f"{plat}\t{c}\t{s}\t{e}\t{rd.query_length}\t{hp}\t{v1}\t{v2}\t{','.join(st)}\n")
    return plat, c, lines


if __name__ == '__main__':
    os.makedirs(outd, exist_ok=True)
    V = load_variants()
    with open(f'{outd}/variants.tsv', 'w') as fo:
        fo.write('vid\tchrom\tpos\tref\talt\ttype\tL\tctx\tunit\ttract\tcarry_hap\ttcn\tlabel\n')
        for c in CHROMS:
            for i, v in enumerate(V.get(c, [])):
                fo.write(f"{c}:{i}\t{c}\t{v['pos']}\t{v['ref']}\t{v['alt']}\t{v['type']}\t{v['L']}\t{v['ctx']}\t"
                         f"{v['unit']}\t{v['tract']}\t{v['hap']}\t{v['tcn']}\t{v['label']}\n")
    print('variants', {c: len(V[c]) for c in V}, flush=True)
    jobs = [(p, c, V[c]) for p in plats for c in CHROMS if V.get(c)]
    fh = {p: open(f'{outd}/{p}.reads.tsv', 'w') for p in plats}
    with Pool(nproc) as pool:
        for plat, c, lines in pool.imap_unordered(work, jobs):
            fh[plat].writelines(lines); fh[plat].flush(); print(plat, c, len(lines), flush=True)
    for f in fh.values(): f.close()
