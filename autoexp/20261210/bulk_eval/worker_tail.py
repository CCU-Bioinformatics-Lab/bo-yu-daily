"""Per (line, chrom) pileup -> per-SNV HP counts, germline sample counts, SNV pair co-occurrence.

Usage (repo root): python3 autoexp/20261210/bulk/worker.py LINE CHROM
Reads WORK/<LINE>/<CHROM>.sites.tsv (from prep.py); runs samtools mpileup on the tumor CRAM (with read names)
and on the normal CRAM at the same positions; writes WORK/<LINE>/<CHROM>.{snv,germ,pairs}.tsv.

Read filters (both CRAMs): MAPQ >= 20, base quality >= 10, skip unmapped/secondary/supplementary/QC-fail/dup
(--ff 0xF04), no BAQ, no depth cap.
Read HP rule (tumor): for each read, at every phased germline het it covers (base quality >= 10), count bases
equal to the HP1 allele (n1) or HP2 allele (n2), separately per phase block (PS). Use the PS with the most
informative sites; read is HP1 if n1+n2 >= 2 and n1/(n1+n2) >= 0.7, HP2 symmetrically, otherwise unphased.
(Same MIN_INF=2 / AGREE=0.7 / MAPQ 20 as the HG008 table, lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild.)
SNV ps = most common PS among HP-tagged reads at the SNV; tagged reads from another PS count as unphased
(their number is in n_otherps).
"""
import bisect
import collections as co
import subprocess
import sys
from pathlib import Path

LINE, CHROM = sys.argv[1], sys.argv[2]
WORK = Path('/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/work') / LINE
WORK2 = Path('/bip8_disk/boyu114/autoexp_20261210_data/real/bulk_tail/run') / LINE; WORK2.mkdir(parents=True, exist_ok=True)
REF = '/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta'
BAMS = '/big8_disk/Google_somatic_data/bams'
TUM = f'{BAMS}/{LINE}/{LINE}_Tumor_ONT.GRCh38.sorted.cram'
NOR = f'{BAMS}/{LINE}/{LINE}_Normal_ONT.GRCh38.sorted.cram'
MIN_INF, AGREE = 2, 0.7
LOCAL = 100_000      # +- window for local het depth (CN proxy)
PAIR_WIN, PAIR_CAP = 60_000, 300


def parse_bases(s):
    """mpileup base string -> list of per-read uppercase base ('*' deletion), aligned with quals/qnames."""
    out, i, n = [], 0, len(s)
    while i < n:
        ch = s[i]
        if ch == '^':
            i += 2
            continue
        if ch == '$':
            i += 1
            continue
        if ch in '+-':
            j = i + 1
            while s[j].isdigit():
                j += 1
            i = j + int(s[i + 1:j])
            continue
        out.append(ch)
        i += 1
    return out


def mpileup(cram, qname):
    cmd = ['samtools', 'mpileup', '-f', REF, '-r', CHROM, '-l', str(WORK / f'{CHROM}.pos'), '-B', '-d', '0',
           '-q', '20', '-Q', '10', '--ff', '0xF04']
    if qname:
        cmd.append('--output-QNAME')
    cmd.append(cram)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for l in p.stdout:
        f = l.rstrip('\n').split('\t')
        refb = f[2].upper()
        if f[3] == '0':
            yield int(f[1]), [], ([] if qname else None)
            continue
        b = [refb if x in '.,' else x.upper() for x in parse_bases(f[4])]
        yield int(f[1]), b, (f[6].split(',') if qname else None)
    if p.wait() != 0:
        sys.exit(f'samtools failed on {cram}')


def main():
    sites = {}
    for l in open(WORK / f'{CHROM}.sites.tsv'):
        f = l.rstrip('\n').split('\t')
        sites[int(f[0])] = (f[1], f[2], f[3], f[4], f[5], f[6], f[7] == '1')
    # tumor pass
    rd = co.defaultdict(lambda: co.defaultdict(lambda: [0, 0]))   # qname -> ps -> [n1, n2]
    snv_reads = {}                                                  # pos -> [(qname, 'R'|'A'|'O')]
    tum = {}                                                        # pos -> (depth, ref, alt) ; hets: (depth, n_hp1base, n_hp2base, ref, alt)
    for pos, b, qn in mpileup(TUM, True):
        s = sites.get(pos)
        if s is None:
            continue
        kind, ref, alt, h1, h2, ps, _ = s
        if qn is None:
            qn = []
        if len(qn) != len(b):
            sys.exit(f'qname/base mismatch at {CHROM}:{pos} {len(qn)} {len(b)}')
        if kind == 'H':
            n1 = n2 = d = 0
            for q, x in zip(qn, b):
                if x == '*':
                    continue
                d += 1
                if x == h1:
                    rd[q][ps][0] += 1
                    n1 += 1
                elif x == h2:
                    rd[q][ps][1] += 1
                    n2 += 1
            tum[pos] = (d, n1, n2, n1 if h1 == ref else n2, n2 if h1 == ref else n1)
        else:
            lst = [(q, 'R' if x == ref else 'A' if x == alt else 'O') for q, x in zip(qn, b) if x != '*']
            snv_reads[pos] = lst
    tag = {}
    for q, d in rd.items():
        ps, (n1, n2) = max(d.items(), key=lambda kv: kv[1][0] + kv[1][1])
        t = n1 + n2
        if t >= MIN_INF and n1 / t >= AGREE:
            tag[q] = (ps, 1)
        elif t >= MIN_INF and n2 / t >= AGREE:
            tag[q] = (ps, 2)
    del rd
    # normal pass
    nor = {}
    for pos, b, _ in mpileup(NOR, False):
        s = sites.get(pos)
        if s is None:
            continue
        if s[0] == 'S' or s[6]:
            bb = [x for x in b if x != '*']
            nor[pos] = (len(bb), bb.count(s[1]), bb.count(s[2]))
        else:
            nor[pos] = (sum(x != '*' for x in b), 0, 0)
    # het arrays for local CN proxy
    hpos = sorted(p for p, s in sites.items() if s[0] == 'H')
    # germline sample
    with open(WORK2 / f'{CHROM}.germ.tsv', 'w') as o:
        for p in hpos:
            s = sites[p]
            if not s[6]:
                continue
            t = tum.get(p, (0, 0, 0, 0, 0))
            n = nor.get(p, (0, 0, 0))
            o.write(f'{CHROM}\t{p}\t{s[1]}\t{s[2]}\t{s[3]}\t{s[5]}\t{t[0]}\t{t[3]}\t{t[4]}\t{n[0]}\t{n[1]}\t{n[2]}\n')
    # SNV table
    spos = sorted(p for p, s in sites.items() if s[0] == 'S')
    with open(WORK2 / f'{CHROM}.snv.tsv', 'w') as o:
        for p in spos:
            _, ref, alt, *_ = sites[p]
            lst = snv_reads.get(p, [])
            pss = co.Counter(tag[q][0] for q, _ in lst if q in tag)
            sps = pss.most_common(1)[0][0] if pss else '.'
            c = co.Counter()
            nother = 0
            for q, a in lst:
                if a == 'O':
                    continue
                t = tag.get(q)
                if t is None:
                    h = 'u'
                elif t[0] != sps:
                    h = 'u'
                    nother += 1
                else:
                    h = str(t[1])
                c[h + a] += 1
            nr = sum(a == 'R' for _, a in lst)
            na = sum(a == 'A' for _, a in lst)
            n = nor.get(p, (0, 0, 0))
            lo, hi = bisect.bisect_left(hpos, p - LOCAL), bisect.bisect_right(hpos, p + LOCAL)
            ld = lnd = lh1 = lh2 = nps = 0
            for hp_ in hpos[lo:hi]:
                t = tum.get(hp_, (0, 0, 0, 0, 0))
                ld += t[0]
                lnd += nor.get(hp_, (0,))[0]
                if sites[hp_][5] == sps:
                    lh1 += t[1]
                    lh2 += t[2]
                    nps += 1
            o.write('\t'.join(map(str, (
                CHROM, p, ref, alt, len(lst), nr, na, c['1R'], c['1A'], c['2R'], c['2A'], c['uR'], c['uA'],
                sps, nother, n[0], n[1], n[2], hi - lo, ld, lnd, nps, lh1, lh2))) + '\n')
    # pairs
    with open(WORK2 / f'{CHROM}.pairs.tsv', 'w') as o:
        for i, p in enumerate(spos):
            di = {q: a for q, a in snv_reads.get(p, []) if a != 'O'}
            for p2 in spos[i + 1:i + 1 + PAIR_CAP]:
                if p2 - p > PAIR_WIN:
                    break
                both = aa = a1 = a2 = 0
                for q, a in snv_reads.get(p2, []):
                    x = di.get(q)
                    if x is None or a == 'O':
                        continue
                    both += 1
                    aa += x == 'A' and a == 'A'
                    a1 += x == 'A' and a == 'R'
                    a2 += x == 'R' and a == 'A'
                o.write(f'{CHROM}\t{p}\t{p2}\t{both}\t{aa}\t{a1}\t{a2}\n')
    print(LINE, CHROM, 'snv', len(spos), 'hets', len(hpos), 'tagged_reads', len(tag), flush=True)


if __name__ == '__main__':
    main()
