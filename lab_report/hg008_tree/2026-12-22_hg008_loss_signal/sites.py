"""SNV sites from the 8 HG008 clones (DeepSomatic, PASS, QUAL >= 20), with the assembly haplotype of each. Uses clone and normal-assembly data only, not the bulk.
usage: python3 sites.py > sites.txt"""
import collections, glob, subprocess, csv
C = '/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones'; N8 = ['3E4', 'SC6', '2D6', '2E6', 'SC14', 'SC28', 'SC24', 'SC9']
V = {}
for c in N8:
    f = glob.glob(f'{C}/*/*/*/analysis/GRCh38/*/*/small_variants/HG008T-{c}.deepsomatic.vcf.gz')[0]; V[c] = {}
    q = subprocess.run(['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER[\t%AD\t%VAF]\n', f], capture_output=True, text=True).stdout
    for l in q.splitlines():
        ch, p, r, a, ql, fl, ad, vaf = l.split('\t')
        if len(r) == len(a) == 1 and fl == 'PASS' and ch != 'chrY': V[c][ch, int(p), r, a] = (float(ql), float(vaf), ad)
R = {'lost7': ('chr7', 62_909_001, 74_244_000), 'lost8': ('chr7', 77_900_000, 159_286_000), 'one_one': ('chr7', 7_802_001, 57_989_000)}
inr = lambda k, r: k[0] == R[r][0] and R[r][1] <= k[1] <= R[r][2]
allk = set().union(*V.values()); out = []
for k in sorted(allk):
    have = [c for c in N8 if k in V[c]]; good = [c for c in have if V[c][k][0] >= 20 and V[c][k][1] >= .25]
    if not good: continue
    kind = 'all8' if len(have) == 8 else '3E4_only' if have == ['3E4'] else 'A7' if have == N8[1:] else 'other'
    out.append((k, kind, len(have), V['3E4'].get(k, (0, 0, '.'))))
with open('tables/clone_sites.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow('chrom pos ref alt kind n_clones vaf_3E4 region'.split())
    for k, kind, n, v in out: w.writerow([*k, kind, n, v[1], next((r for r in R if inr(k, r)), '')])
for r, (ch, a, b) in R.items():
    n = collections.Counter(kind for k, kind, _, _ in out if inr(k, r)); print(r, ch, a, b, f'{(b - a) / 1e6:.1f} Mb', dict(n), '| per Mb', {k: round(v / (b - a) * 1e6, 2) for k, v in n.items()})
g = collections.Counter(kind for _, kind, _, _ in out); print('genome', dict(g))
vb = sorted(v[1] for k, kind, _, v in out if inr(k, 'lost7') and kind == '3E4_only'); print('3E4_only in lost7: VAF in 3E4', [round(x, 2) for x in vb])
