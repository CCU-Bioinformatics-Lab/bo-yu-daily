"""S1 step 3 summary from links.tsv: per config and tree group, how many clone pairs / trees gain a first informative link from SV-SNV reads."""
import csv, sys, collections
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
ORDER = {5, 22, 26, 35, 36, 45, 63, 77}                                   # clusters right, siblings ordered parent->child
KWRONG = {4, 8, 20, 24, 25, 28, 34, 41, 42, 60}                           # 3 -> 2 clusters
ONEWRONG = {9, 10, 12, 19, 32, 39, 71}                                    # K right, one-to-one wrong
BRANCH = {5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77}
by = collections.defaultdict(list)
for r in rows: by[(r["config"], int(r["seed"]))].append(r)
cfgs = sorted({r["config"] for r in rows}, key=lambda c: (int(c.split("_")[0]), int(c.split("_")[1])))
print("config\tgroup\tpairs_kind\tn_pairs\tSNV-only linked\tSNV+SV linked\tnew from SV\ttrees with new link\tmean SV-SNV inf rows/pair")
def emit(cfg, gname, seeds, pick, kind):
    pairs = []
    for s in seeds:
        pairs += [(s, r) for r in pick(by[(cfg, s)])]
    if not pairs: return
    a = sum(int(r["snv_inf"]) > 0 for _, r in pairs)
    b = sum(int(r["snv_inf"]) + int(r["sv_inf"]) > 0 for _, r in pairs)
    new_trees = {s for s, r in pairs if int(r["snv_inf"]) == 0 and int(r["sv_inf"]) > 0}
    m = sum(int(r["sv_inf"]) for _, r in pairs) / len(pairs)
    print(cfg, gname, kind, len(pairs), a, b, b - a, f"{len(new_trees)}/{len(seeds)} {sorted(new_trees)}" if new_trees else f"0/{len(seeds)}", round(m, 2), sep="\t")
sib = lambda rs: [r for r in rs if r["rel"] == "sibling"]
nest = lambda rs: [r for r in rs if r["rel"] == "nested"]
def closest(rs):  # the clone pair with the closest CCF (most likely merged)
    return [min(rs, key=lambda r: abs(float(r["ccf_a"]) - float(r["ccf_b"])))]
allseeds = sorted({s for _, s in by})
for cfg in cfgs:
    emit(cfg, "order-fail(8)", sorted(ORDER), sib, "sibling")
    emit(cfg, "branching(25)", sorted(BRANCH), sib, "sibling")
    emit(cfg, "all(50)", allseeds, nest, "nested")
    emit(cfg, "K-wrong(10)", sorted(KWRONG), closest, "closest-CCF")
    emit(cfg, "1to1-wrong(7)", sorted(ONEWRONG), closest, "closest-CCF")
    emit(cfg, "clust-fail(17)", sorted(KWRONG | ONEWRONG), lambda rs: rs, "all pairs")
