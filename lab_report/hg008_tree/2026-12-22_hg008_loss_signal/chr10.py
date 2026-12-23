"""usage: python3 chr10.py > chr10.txt   SNVs of the trunk and of the A clade on chr10 0-94 Mb, read by read haplotype in the bulk"""
import collections, csv, glob, random, subprocess, sys
sys.argv = ['x', 'none']; import bulk
from concurrent.futures import ProcessPoolExecutor
C = '/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones'; N8 = ['3E4', 'SC6', '2D6', '2E6', 'SC14', 'SC28', 'SC24', 'SC9']; random.seed(1)
if __name__ == '__main__':
    V = {}
    for c in N8:
        f = glob.glob(f'{C}/*/*/*/analysis/GRCh38/*/*/small_variants/HG008T-{c}.deepsomatic.vcf.gz')[0]
        q = subprocess.run(['bcftools', 'query', '-r', 'chr10:1-94000000', '-i', 'FILTER="PASS" && QUAL>=20 && TYPE="snp"', '-f', '%POS\t%REF\t%ALT\n', f], capture_output=True, text=True).stdout
        for l in q.splitlines(): V.setdefault(tuple(l.split('\t')), set()).add(c)
    A = {'SC6', '2D6', 'SC14', 'SC28', 'SC24', 'SC9'}   # 2E6 lost 0-39 Mb, so it is not required
    T = {k: 'trunk' if A | {'3E4'} <= v else 'A' for k, v in V.items() if A <= v}
    J = [(s, 'chr10', int(k[0]), k[1], k[2]) for s in ('PacBio', 'ONT', 'UL') for k in T]
    with ProcessPoolExecutor(30) as ex: R = list(ex.map(bulk.snv, J, chunksize=4))
    with open('tables/chr10_snv.tsv', 'w') as o: w = csv.writer(o, delimiter='\t', lineterminator='\n'); w.writerow('kind set chrom pos ref alt h1_alt h1_ref h2_alt h2_ref un_alt un_ref'.split()); [w.writerow([T[str(r[2]), r[3], r[4]], *r]) for r in R]
    P = collections.defaultdict(lambda: [0] * 4)
    for r in R:
        for i in range(4): P[r[2], r[3], r[4]][i] += r[5 + i]
    side = {k: 'hap1' if v[0] > v[2] else 'hap2' for k, v in P.items() if v[0] + v[2] >= 5 and min(v[0], v[2]) <= .1 * max(v[0], v[2])}
    print('SNVs', dict(collections.Counter(T.values())), '| assigned to a haplotype', dict(collections.Counter((T[str(k[0]), k[1], k[2]], h) for k, h in side.items())))
    f = lambda v: sum(a for a, _ in v) / sum(a + b for a, b in v)
    for kd in ('trunk', 'A'):
        for h, i in (('hap1', 5), ('hap2', 7)):
            for s in ('PacBio', 'ONT', 'UL'):
                v = [(r[i], r[i + 1]) for r in R if r[0] == s and T[str(r[2]), r[3], r[4]] == kd and side.get((r[2], r[3], r[4])) == h and r[i] + r[i + 1] > 0]
                if v: b = sorted(f(random.choices(v, k=len(v))) for _ in range(2000)); print(f'{kd} SNVs on {h}, {s}: own-haplotype VAF {f(v):.3f} (95% CI {b[50]:.3f}-{b[1949]:.3f}), {len(v)} SNVs, {sum(a + c for a, c in v)} reads')
