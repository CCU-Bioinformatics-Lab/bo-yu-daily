"""X1: reads whose same-hap SNVs carry >=3 distinct tree labels (the only reads where a 3-SNV haplotype could say more
than its pairs), and where they sit. usage: python3 triple.py <snv_table.tsv> <reads_dir> PLATFORM [...]"""
import sys, collections
tab, rdir, plats = sys.argv[1], sys.argv[2], sys.argv[3:]
S = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom': H = f; continue
    r = dict(zip(H, f))
    S[(r['chrom'], int(r['pos']))] = (r['label'] if r['cls'] in ('truncal', 'private', 'shared_clean') else None, r['bench_hap'])
for plat in plats:
    n = collections.Counter(); loc = collections.Counter(); pat = collections.Counter()
    for l in open(f'{rdir}/{plat}.reads.tsv'):
        f = l.rstrip('\n').split('\t'); c, hp = f[1], f[4]
        st = [(int(x.split(':')[0]), x.split(':')[1]) for x in f[8].split(',')]
        if hp == '0': continue
        # same-hap SNVs: benchmark-phased to this hp, or non-benchmark SNV carrying ALT on this read
        sh = [(p, s) for p, s in st if s in 'AR' and (S[(c, p)][1] == hp or (S[(c, p)][1] not in '12' and s == 'A'))]
        labs = {}
        for p, s in sh:
            lb = S[(c, p)][0]
            if lb: labs.setdefault(lb, set()).add(s)
        k = len(labs)
        if k >= 3 and any('A' in v for v in labs.values()):
            n['>=3 labels'] += 1; loc[(c, int(f[2]) // 1_000_000)] += 1
            pat[' '.join(sorted(('T' if len(lb.split(',')) == 8 else str(len(lb.split(',')))) + ''.join(sorted(v)) for lb, v in labs.items()))] += 1
        elif k == 2: n['2 labels'] += 1
        n['tagged reads'] += 1
    print(plat, dict(n), 'top Mb bins', loc.most_common(6))
    print('  label-size+states (T=truncal; A alt R ref):', pat.most_common(8))
