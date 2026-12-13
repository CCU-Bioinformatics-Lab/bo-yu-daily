"""S1 step 1a: somatic SVs (Severus, NIST/BCM, PacBio Revio) in the 8 HG008 clones -> sharing pattern -> tree branch.
Rule (like the SNV tree, lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild): PASS, chr1-22/X, VAF >= vmin in a clone = present.
Match across clones: same SVTYPE, |pos diff| <= 1000 bp (BND: mate chrom same and mate pos within 1000 bp). Union over clones.
A call present in a clone only below vmin (but PASS, VAF >= 0.05) is 'weak' -> pattern reported with and without weak calls."""
import glob, gzip, re, collections, sys
ROOT = "/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones"
CLONES = ["2D6", "2E6", "3E4", "SC14", "SC24", "SC28", "SC6", "SC9"]
ALL = frozenset(CLONES)
CLADES = {  # README tree (2026-11-07)
    ALL: "truncal",
    ALL - {"3E4"}: "A (7 clones, not 3E4)",
    ALL - {"3E4", "SC6"}: "B (6 clones)",
    frozenset({"2D6", "2E6"}): "{2D6,2E6}",
    frozenset({"SC14", "SC24", "SC28", "SC9"}): "{SC14,SC24,SC28,SC9}",
    frozenset({"SC14", "SC28"}): "{SC14,SC28}",
    frozenset({"SC24", "SC9"}): "{SC24,SC9}",
}
CHR = {f"chr{i}" for i in list(range(1, 23)) + ["X"]}
vmin = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
calls = []  # (clone, type, chrom, pos, mchrom, mpos, vaf, svlen)
for c in CLONES:
    f = glob.glob(f"{ROOT}/*/{c}/*/analysis/GRCh38/*/*/structural_variants/*severus.somatic.vcf.gz")
    assert len(f) == 1, (c, f)
    seen_bnd = set()
    for line in gzip.open(f[0], "rt"):
        if line[0] == "#": continue
        x = line.rstrip("\n").split("\t")
        if x[6] != "PASS" or x[0] not in CHR: continue
        info = x[7]
        t = re.search(r"SVTYPE=([^;]+)", info).group(1)
        fmt = dict(zip(x[8].split(":"), x[9].split(":")))
        vaf = float(fmt["VAF"])
        if vaf < 0.05: continue
        mc, mp = None, None
        if t == "BND":
            m = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", x[4])
            mc, mp = m.group(1), int(m.group(2))
            if mc not in CHR: continue
            a, b = (x[0], int(x[1])), (mc, mp)
            if (b, a) in seen_bnd: continue   # count each junction once
            seen_bnd.add((a, b))
        L = re.search(r"SVLEN=(-?\d+)", info)
        calls.append((c, t, x[0], int(x[1]), mc, mp, vaf, abs(int(L.group(1))) if L else None))
# union-find over calls
par = list(range(len(calls)))
def find(i):
    while par[i] != i:
        par[i] = par[par[i]]; i = par[i]
    return i
idx = collections.defaultdict(list)
for i, k in enumerate(calls): idx[(k[1], k[2])].append(i)
for key, ii in idx.items():
    ii.sort(key=lambda i: calls[i][3])
    for a in range(len(ii)):
        for b in range(a + 1, len(ii)):
            p, q = calls[ii[a]], calls[ii[b]]
            if q[3] - p[3] > 1000: break
            if p[1] == "BND" and not (p[4] == q[4] and abs(p[5] - q[5]) <= 1000): continue
            par[find(ii[a])] = find(ii[b])
groups = collections.defaultdict(list)
for i in range(len(calls)): groups[find(i)].append(calls[i])
def label(s):
    if not s: return None
    if s in CLADES: return CLADES[s]
    if len(s) == 1: return "private"
    return "off-tree (incompatible)"
rows = collections.Counter(); bytype = collections.Counter()
for g in groups.values():
    strong = frozenset(k[0] for k in g if k[6] >= vmin)
    anyc = frozenset(k[0] for k in g)
    if not strong: continue  # only weak calls everywhere
    t = g[0][1]
    lab = label(strong)
    lab_any = label(anyc)
    rows[(lab, lab_any)] += 1
    bytype[(t, lab)] += 1
print(f"# SV groups with VAF >= {vmin} in >= 1 clone (PASS, chr1-22/X); 'with weak' = pattern using any PASS call VAF >= 0.05")
print("pattern(strong)\tpattern(with weak)\tn")
for k, n in sorted(rows.items(), key=lambda z: -z[1]): print(k[0], k[1], n, sep="\t")
tot = collections.Counter()
for (a, b), n in rows.items(): tot[a] += n
print("\n# totals by strong pattern:", dict(tot), "sum", sum(tot.values()))
print("\n# SVTYPE x strong pattern")
for k, n in sorted(bytype.items()): print(k[0], k[1], n, sep="\t")
