"""Why base and A1 disagree: for SNVs grouped by (base clone, A1 clone), compare total VAF, VAF on the
SNV's own HP, and that HP's share of the site's phased depth. Clones are ranked by CCF (0 = trunk).
Usage: python3 -I base_vs_a1_vaf.py RUN_DIR BASE_RUN A1_RUN > base_vs_a1_vaf.tsv   (e.g. base_h1 a1_h3)
SNVs with snv_hp NA are skipped.
"""
import csv, sys, statistics as st, collections
d, rb, ra = sys.argv[1:4]
data = {r["mutation_id"]: r for r in csv.DictReader(open(f"{d}/in/data_hp.tsv"), delimiter="\t")}
def ranks(run):
    rows = list(csv.DictReader(open(f"{d}/run_{run}_map.tsv"), delimiter="\t"))
    cc = sorted({(float(x["ccf"]), x["clone_id"]) for x in rows}, reverse=True)
    rk = {c: i for i, (_, c) in enumerate(cc)}
    return {x["mutation_id"]: (rk[x["clone_id"]], float(x["ccf"])) for x in rows}
B, A = ranks(rb), ranks(ra)
groups = collections.defaultdict(list)
for k, r in data.items():
    if r["snv_hp"] == "NA": continue
    h, o = ("1", "2") if r["snv_hp"] == "HP1" else ("2", "1")
    ah, rh, ao, ro = (int(r[c]) for c in (f"alt_hp{h}", f"ref_hp{h}", f"alt_hp{o}", f"ref_hp{o}"))
    tot = int(r["alt_counts"]) + int(r["ref_counts"])
    groups[(B[k], A[k])].append((int(r["alt_counts"]) / tot, ah / max(ah + rh, 1), (ah + rh) / max(ah + rh + ao + ro, 1)))
print("base_rank\tbase_ccf\ta1_rank\ta1_ccf\tn_snv\tmedian_total_vaf\tmedian_own_hp_vaf\tmedian_own_hp_depth_share")
for (b, a), v in sorted(groups.items(), key=lambda kv: -len(kv[1])):
    print(f"{b[0]}\t{b[1]}\t{a[0]}\t{a[1]}\t{len(v)}\t{st.median(x[0] for x in v):.3f}\t{st.median(x[1] for x in v):.3f}\t{st.median(x[2] for x in v):.3f}")
