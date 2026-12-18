"""EDA 20261215: per-read somatic SNV statistics on real HG008 (reads from read_scan_all.py).
usage: python3 read_stats.py <snv_table.tsv> <reads_dir> PLATFORM [PLATFORM ...]  > read_stats.txt
Reports, per platform:
  - reads covering >=1 SNV: n covered (1/2/>=3) and n alt (0/1/2/>=3); also for subclonal SNVs only
  - SNV pairs on the same read (all, same-HP alt-alt, discordant alt/ref) and distinct SNV pairs by class
  - share of SNVs with >=1 partner (any read covering both) and with >=1 alt-alt read partner
  - read length quantiles (qlen) of reads covering >=1 SNV
Classes: truncal (label class truncal or unlabeled benchmark SNV), sub (private / shared_*)."""
import sys, collections, itertools

tab, rdir, plats = sys.argv[1], sys.argv[2], sys.argv[3:]
CLS = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': continue
    c = f[9]
    CLS[(f[0], int(f[1]))] = 'trunc' if c in ('truncal', '') else 'sub'


def b3(n): return str(n) if n < 3 else '>=3'


def q(v, p): return v[min(len(v) - 1, int(p * len(v)))]


for plat in plats:
    ncov = collections.Counter(); nalt = collections.Counter()
    ncov_sub = collections.Counter(); nalt_sub = collections.Counter()
    qlens = []
    pair_cov = collections.Counter()            # distinct pairs covered by >=1 read, by class pair
    pair_aa = collections.Counter()             # distinct pairs with >=1 alt-alt read
    pair_disc = collections.Counter()           # distinct pairs with >=1 (alt,ref) or (ref,alt) read, same HP
    partner = set(); partner_aa = set()
    seen_cov, seen_aa, seen_disc = set(), set(), set()
    reads_multi_alt_sub = 0
    for l in open(f'{rdir}/{plat}.reads.tsv'):
        f = l.rstrip('\n').split('\t')
        c = f[1]; qlen = int(f[4]); hp = f[5]
        st = [(int(x.split(':')[0]), x.split(':')[1]) for x in f[9].split(',')]
        st = [(p, s) for p, s in st if s in 'AR']
        if not st: continue
        qlens.append(qlen)
        ncov[b3(len(st))] += 1
        na = sum(s == 'A' for _, s in st); nalt[b3(na)] += 1
        sub = [(p, s) for p, s in st if CLS.get((c, p)) == 'sub']
        if sub:
            ncov_sub[b3(len(sub))] += 1
            nas = sum(s == 'A' for _, s in sub); nalt_sub[b3(nas)] += 1
            if na >= 2 and nas >= 1: reads_multi_alt_sub += 1
        for (p1, s1), (p2, s2) in itertools.combinations(st, 2):
            k = (c, p1, p2)
            cp = '-'.join(sorted((CLS.get((c, p1), 'NA'), CLS.get((c, p2), 'NA'))))
            if k not in seen_cov:
                seen_cov.add(k); pair_cov[cp] += 1; partner.add((c, p1)); partner.add((c, p2))
            if s1 == 'A' and s2 == 'A' and k not in seen_aa:
                seen_aa.add(k); pair_aa[cp] += 1; partner_aa.add((c, p1)); partner_aa.add((c, p2))
            if hp != '0' and s1 != s2 and k not in seen_disc:
                seen_disc.add(k); pair_disc[cp] += 1
    nsnv = len(CLS); nsub = sum(v == 'sub' for v in CLS.values())
    tot = sum(ncov.values()); tots = sum(ncov_sub.values())
    qlens.sort()
    print(f'## {plat}')
    print(f'reads covering >=1 SNV (A/R state): {tot}; qlen median {q(qlens,.5)} p10 {q(qlens,.1)} p90 {q(qlens,.9)}')
    print('  covered SNVs per read: ' + ' '.join(f'{k}:{ncov[k]} ({ncov[k]/tot:.3f})' for k in ('1', '2', '>=3')))
    print('  alt SNVs per read:     ' + ' '.join(f'{k}:{nalt[k]} ({nalt[k]/tot:.3f})' for k in ('0', '1', '2', '>=3')))
    print(f'reads covering >=1 subclonal SNV: {tots}')
    print('  covered sub SNVs:      ' + ' '.join(f'{k}:{ncov_sub[k]} ({ncov_sub[k]/tots:.3f})' for k in ('1', '2', '>=3')))
    print('  alt sub SNVs:          ' + ' '.join(f'{k}:{nalt_sub[k]} ({nalt_sub[k]/tots:.3f})' for k in ('0', '1', '2', '>=3')))
    print(f'  reads with >=2 alt SNVs incl. >=1 subclonal alt: {reads_multi_alt_sub}')
    print(f'distinct SNV pairs covered by >=1 read: {sum(pair_cov.values())}  ' + str(dict(pair_cov)))
    print(f'distinct pairs with >=1 alt-alt read:   {sum(pair_aa.values())}  ' + str(dict(pair_aa)))
    print(f'distinct pairs with >=1 discordant read (HP known): {sum(pair_disc.values())}  ' + str(dict(pair_disc)))
    sp = sum(CLS[x] == 'sub' for x in partner); spa = sum(CLS[x] == 'sub' for x in partner_aa)
    print(f'SNVs with >=1 covered partner: {len(partner)}/{nsnv} ({len(partner)/nsnv:.3f}); subclonal {sp}/{nsub} ({sp/nsub:.3f})')
    print(f'SNVs with >=1 alt-alt partner: {len(partner_aa)}/{nsnv} ({len(partner_aa)/nsnv:.3f}); subclonal {spa}/{nsub} ({spa/nsub:.3f})')
    print()
