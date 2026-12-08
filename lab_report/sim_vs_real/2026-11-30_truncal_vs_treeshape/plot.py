"""Figure for README: class fractions by truncal tertile (N=3 and N>=3), and stratified test per type."""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d = sys.argv[1] if len(sys.argv) > 1 else "."
A = list(csv.DictReader(open(f"{d}/class_by_truncal_tertile.tsv"), delimiter="\t"))
T = list(csv.DictReader(open(f"{d}/stratified_tests.tsv"), delimiter="\t"))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1.3, 1.3, 1.6]})
col = {"linear": "#4C78A8", "mixed": "#BBBBBB", "star": "#E45756"}
for k, (nset, title) in enumerate((("N=3", "N = 3 (main + 2 subclones)"), ("N>=3", "N >= 3 (all)"))):
    a = ax[k]; xs = []; labs = []
    rows = [r for r in A if r["type"] == "ALL" and r["N_set"] == nset]
    for i, r in enumerate(rows):
        n = int(r["n"]); b = 0
        for c in ("linear", "mixed", "star"):
            v = int(r[c]) / n
            a.bar(i + (0.6 if r["dataset"] == "TCGA" else 0), v, bottom=b, color=col[c], width=0.8,
                  label=c if i == 0 else None)
            b += v
        labs.append(f"{r['dataset']}\n{r['truncal_tertile'].split('_')[1]}\n{r['truncal_range']}\nn={n}")
        xs.append(i + (0.6 if r["dataset"] == "TCGA" else 0))
    if nset == "N=3":
        a.axhline(0.662, ls="--", color="k", lw=1); a.text(xs[-1] + 0.5, 0.67, "diplosim\nlinear 66%", fontsize=8, ha="right")
    a.set_xticks(xs); a.set_xticklabels(labs, fontsize=7); a.set_ylim(0, 1); a.set_ylabel("fraction of tumours")
    a.set_title(title, fontsize=10)
ax[0].legend(fontsize=8, loc="upper left")
a = ax[2]
rows = [r for r in T if r["diff_nonlinear_minus_linear"] != "nan"]
for i, r in enumerate(rows):
    v, p = float(r["diff_nonlinear_minus_linear"]), float(r["p_nonlinear"])
    a.scatter(v, i, color="#E45756" if p < 0.05 else "#888888", s=18 + float(r["n_used_nonlinear"]) / 20)
a.axvline(0, color="k", lw=0.8)
a.set_yticks(range(len(rows))); a.set_yticklabels([f"{r['dataset']} {r['type'].split('(')[0]}" for r in rows], fontsize=7)
a.set_xlabel("same type & N: rank(truncal) non-linear minus linear\n(>0 = branched trees have higher truncal; red = p<0.05)", fontsize=8)
a.set_title("Stratified test (within type x N)", fontsize=10)
fig.tight_layout(); fig.savefig(f"{d}/class_by_truncal.png", dpi=130); fig.savefig(f"{d}/class_by_truncal.svg")
