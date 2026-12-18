"""outer_2/regional (autoexp 20261214): germline het allele balance around truncal SNVs, HG008.

Regions = truncal SNV positions (ONT + PacBio labels) +- FLANK, merged. Every primary non-dup MAPQ>=20 read is
processed once (assigned to the chunk where it starts). At each phased germline het (biallelic SNV, HG008-N
phased het, HG008-T same GT) the read's HP is set like build_input.py: other hets on the same read within
+-20 kb, >=2 informative, >=70% agree (target het excluded). Output per het:
chrom pos alt_hp(1/2 = HP carrying ALT) one_one  then counts on altHP reads: alt ref ; on refHP reads: alt ref ;
unphased: alt ref.
Run from repo root: python3 autoexp/20261214/outer_2/regional/het_balance.py OUT --bam BAM [--flank 200000] [--jobs 8]
"""
import argparse, bisect, collections as co, sys
from multiprocessing import Pool
import pandas as pd
import pysam

sys.path.insert(0, 'lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild')
from build_input import FULL, one_one, inside  # noqa: E402

CH = 500_000
SEG = None


def hets(c, lo, hi):
    out = []
    for r in pysam.VariantFile(FULL).fetch(c, max(0, lo), hi):
        if len(r.ref) != 1 or len(r.alts or ()) != 1 or len(r.alts[0]) != 1:
            continue
        n, t = r.samples['HG008-N'], r.samples['HG008-T']
        if not n.phased or n['GT'] is None or sorted(n['GT']) != [0, 1] or tuple(t['GT']) != tuple(n['GT']):
            continue
        al = (r.ref, r.alts[0])
        out.append((r.pos - 1, al[n['GT'][0]], al[n['GT'][1]], 2 if n['GT'][0] == 0 else 1, r.ref))
    return out


def walk(rd, sp):
    out = []
    rpos, qpos = rd.reference_start, 0
    j = bisect.bisect_left(sp, rpos)
    for op, L in rd.cigartuples:
        if j >= len(sp):
            break
        if op in (0, 7, 8):
            while j < len(sp) and sp[j] < rpos + L:
                out.append((j, qpos + sp[j] - rpos)); j += 1
            rpos += L; qpos += L
        elif op in (2, 3):
            while j < len(sp) and sp[j] < rpos + L:
                j += 1
            rpos += L
        elif op in (1, 4):
            qpos += L
    return out


def work(job):
    c, s, e, first, bam_path = job
    bam = pysam.AlignmentFile(bam_path)
    reads = []
    maxend = e
    for rd in bam.fetch(c, s, e):
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.mapping_quality < 20:
            continue
        if rd.reference_start >= e or (rd.reference_start < s and not first):
            continue
        reads.append(rd); maxend = max(maxend, rd.reference_end)
    if not reads:
        return {}, {}
    minst = min(rd.reference_start for rd in reads)
    H = hets(c, minst, maxend)
    sp = [h[0] for h in H]
    cnt = co.defaultdict(lambda: [0] * 6)
    for rd in reads:
        hit = walk(rd, sp)
        if not hit:
            continue
        seq = rd.query_sequence
        P, C = [], []
        for j, q in hit:
            b = seq[q]
            h = H[j]
            P.append(h[0]); C.append(1 if b == h[1] else 2 if b == h[2] else 3)
        # prefix sums for +-20 kb phasing votes
        n = len(P)
        c1 = [0] * (n + 1); c2 = [0] * (n + 1)
        for i in range(n):
            c1[i + 1] = c1[i] + (C[i] == 1); c2[i + 1] = c2[i] + (C[i] == 2)
        for i, (j, q) in enumerate(hit):
            lo = bisect.bisect_left(P, P[i] - 20000); hi = bisect.bisect_right(P, P[i] + 20000)
            v1 = c1[hi] - c1[lo] - (C[i] == 1); v2 = c2[hi] - c2[lo] - (C[i] == 2)
            tot = v1 + v2
            hp = 1 if tot >= 2 and v1 / tot >= 0.7 else 2 if tot >= 2 and v2 / tot >= 0.7 else 0
            h = H[j]
            if C[i] == 3:
                continue
            allele_hp = C[i]  # which HP's allele the base matches
            is_alt = allele_hp == h[3]
            side = 2 if hp == 0 else (0 if hp == h[3] else 1)
            cnt[h[0]][side * 2 + (0 if is_alt else 1)] += 1
    return {(c, p, next(x[3] for x in H if x[0] == p) if False else None): v for p, v in cnt.items()}, {h[0]: h[3] for h in H}


def main():
    global SEG
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--bam', required=True)
    ap.add_argument('--flank', type=int, default=200_000)
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--limit', type=int, default=0)
    a = ap.parse_args()
    pos = co.defaultdict(list)
    for lab in ['/bip8_disk/boyu114/hg008_haploclone/input/labels.tsv',
                '/bip8_disk/boyu114/hg008_haploclone_pacbio/input/labels.tsv']:
        l = pd.read_csv(lab, sep='\t')
        for m in l.loc[l.layer == 'truncal', 'mutation_id']:
            c, p = m.split('_')[:2]
            pos[c].append(int(p))
    regs = []
    for c, ps in pos.items():
        ps = sorted(set(ps))
        cs, ce = ps[0] - a.flank, ps[0] + a.flank
        for p in ps[1:]:
            if p - a.flank <= ce + a.flank:
                ce = p + a.flank
            else:
                regs.append((c, max(0, cs), ce)); cs, ce = p - a.flank, p + a.flank
        regs.append((c, max(0, cs), ce))
    print('regions', len(regs), 'bp', sum(e - s for _, s, e in regs), flush=True)
    jobs = []
    for c, s, e in regs:
        for k, x in enumerate(range(s, e, CH)):
            jobs.append((c, x, min(e, x + CH), k == 0, a.bam))
    if a.limit:
        jobs = jobs[:a.limit]
    SEG = one_one()
    tot = {}
    ahp = {}
    with Pool(a.jobs) as pool:
        for i, (job, (d, hh)) in enumerate(zip(jobs, pool.imap(work, jobs))):
            for (c, p, _), v in d.items():
                k = (c, p)
                if k in tot:
                    tot[k] = [x + y for x, y in zip(tot[k], v)]
                else:
                    tot[k] = v
                ahp[k] = hh[p]
            if i % 50 == 0:
                print(i, len(jobs), flush=True)
    with open(a.out, 'w') as fo:
        fo.write('chrom\tpos\talt_hp\tone_one\taltHP_alt\taltHP_ref\trefHP_alt\trefHP_ref\tunph_alt\tunph_ref\n')
        for (c, p), v in sorted(tot.items()):
            fo.write(f'{c}\t{p + 1}\t{ahp[(c, p)]}\t{int(inside(SEG, c, p + 1))}\t' + '\t'.join(map(str, v)) + '\n')
    print('done', flush=True)


if __name__ == '__main__':
    main()
