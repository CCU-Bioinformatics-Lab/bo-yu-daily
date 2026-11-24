"""Summarise haploclone runs on HCC1395 1+1 SNVs: one row per (input, mode, seed, clone), plus a figure.
Usage (needs matplotlib, so no -I): python3 haploclone_summary.py WITH_ALT0_DIR NO_ALT0_DIR OUT_PREFIX
Each DIR holds in/data.tsv and run_<mode>_h<seed>_map.{tsv,nwk} from `haploclone --hp-mode <mode> map`.
Clones are ranked by CCF (rank 0 = highest) so seeds can be compared.
"""
import csv, sys, glob, re, os, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
dirs = {"with_alt0": sys.argv[1], "no_alt0": sys.argv[2]}; out = sys.argv[3]
rows = []
for inp, d in dirs.items():
    data = {r["mutation_id"]: r for r in csv.DictReader(open(f"{d}/in/data.tsv"), delimiter="\t")}
    for f in sorted(glob.glob(f"{d}/run_*_h*_map.tsv")):
        mode, seed = re.search(r"run_(\w+?)_h(\d+)_map", f).groups()
        nwk = open(f.replace(".tsv", ".nwk")).read().strip()
        g = collections.defaultdict(list)
        for x in csv.DictReader(open(f), delimiter="\t"): g[x["clone_id"]].append(x)
        order = sorted(g, key=lambda c: -float(g[c][0]["ccf"]))
        for rank, c in enumerate(order):
            xs = g[c]; alts = [int(data[x["mutation_id"]]["alt_counts"]) for x in xs]
            rows.append(dict(input=inp, mode=mode, seed=int(seed), tree=nwk, clone_id=c, ccf_rank=rank, n_snv=len(xs),
                             ccf=xs[0]["ccf"], clonal_prev=xs[0]["clonal_prev"],
                             frac_alt0=f"{sum(a == 0 for a in alts)/len(alts):.3f}", frac_alt_le2=f"{sum(a <= 2 for a in alts)/len(alts):.3f}"))
with open(out + ".tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = "Noto Sans CJK JP"
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, inp in zip(axes, dirs):
    runs = sorted({(r["mode"], r["seed"]) for r in rows if r["input"] == inp}, key=lambda t: (t[0] != "base", t[1]))
    for i, (m, s) in enumerate(runs):
        for r in rows:
            if r["input"] == inp and r["mode"] == m and r["seed"] == s:
                ax.scatter(i, float(r["ccf"]), s=r["n_snv"] / 2 + 8, color="#4C78A8" if m == "base" else "#E45756", alpha=0.7)
                ax.annotate(str(r["n_snv"]), (i, float(r["ccf"])), xytext=(6, -3), textcoords="offset points", fontsize=7)
    ax.set_xticks(range(len(runs))); ax.set_xticklabels([f"{m}\ns{s}" for m, s in runs], fontsize=8)
    ax.set_title({"with_alt0": "含 alt=0（1,094 SNV）", "no_alt0": "去掉 alt=0（990 SNV）"}[inp])
axes[0].set_ylabel("clone CCF（點大小、數字 = SNV 數）")
fig.suptitle("HCC1395 1+1 區 haploclone 分群：藍 = base（只用計數），紅 = A1（加 HP）")
fig.tight_layout(); fig.savefig(out + ".png", dpi=150)
print(len(rows), "rows")
