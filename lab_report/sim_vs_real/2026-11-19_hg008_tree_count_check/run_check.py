#!/usr/bin/env python3
"""Give diplosim's count model the HG008 tree, compare simulated VAF with real HG008 ONT (2026-11-19).

O6 exception accepted by the user 2026-11-19: only checks the count layer; no haploclone scoring, no tuning.
diplosim itself is not changed or run. The count model is copied from diplosim/src/sequencing.rs:144-151
(depth ~ Poisson(coverage x CN / mean CN); alt ~ Binomial(depth, VAF)); in 1+1 with purity 1, VAF = CCF / 2.

Tree (HG008 p23 reference): CCF from 119 single cells (lab_report/hg008_tree/2026-11-07_hg008_sc_check); each real SNV's
branch from /bip8_disk/boyu114/hg008_haploclone/input/labels.tsv. 'other_clade' (lost in one clonal line,
truncal in p23 cells) is treated as CCF 1. 'none' (not in the 8-line list) has no branch and is left out
of the matched comparison.

Two count variants, 100 replicates each, same detection filter as the real calls (alt >= 3, VAF >= 0.07):
  poisson    depth ~ Poisson(mean real depth)                 (diplosim's model)
  realdepth  depth = each SNV's real depth, alt ~ Binomial   (isolates the alt sampling)

Usage: python3 run_check.py OUT_DIR
"""
import csv, math, random, statistics as st, sys, bisect
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc")
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]

out = Path(sys.argv[1])
CCF = {"truncal": 1.0, "other_clade": 1.0, "L111": 111 / 119, "L48": 48 / 119, "L16": 16 / 119}
REAL, SIM, SIM2, GREY = "#C2410C", "#2563EB", "#0F766E", "#9CA3AF"
BINS = [i / 40 for i in range(41)]

lab = {r["mutation_id"]: r["layer"] for r in csv.DictReader(open("/bip8_disk/boyu114/hg008_haploclone/input/labels.tsv"), delimiter="\t")}
rows = list(csv.DictReader(open("/bip8_disk/boyu114/hg008_haploclone/input/data.tsv"), delimiter="\t"))
matched, unlabeled = [], []
for r in rows:
    a, d = int(r["alt_counts"]), int(r["alt_counts"]) + int(r["ref_counts"])
    layer = lab.get(r["mutation_id"], "none")
    (matched if layer in CCF else unlabeled).append((layer, a / d, d))
real = sorted(v for _, v, _ in matched)
mean_depth = st.mean(d for _, _, d in matched)

rng = random.Random(20261119)
def poisson(lam):
    # Knuth for small lambda would be slow at 54; use normal-free exact method via inversion on cumulative.
    L, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= rng.random()
        if p <= L: return k
        k += 1
def binom(n, p): return sum(rng.random() < p for _ in range(n))
def simulate(variant):
    v = []
    for layer, _, d_real in matched:
        d = poisson(mean_depth) if variant == "poisson" else d_real
        a = binom(d, CCF[layer] / 2)
        if d and a >= 3 and a / d >= 0.07:
            v.append(a / d)
    return sorted(v)
def ks(a, b): return max(abs(bisect.bisect_right(a, x) / len(a) - bisect.bisect_right(b, x) / len(b)) for x in sorted(set(a + b))[::2])
def stats(v):
    return {"n": len(v), "median": st.median(v), "sd_truncal_peak": st.pstdev([x for x in v if 0.3 <= x <= 0.7]),
            "frac_lt_0.2": sum(x < 0.2 for x in v) / len(v), "frac_ge_0.7": sum(x >= 0.7 for x in v) / len(v)}

reps = {k: [simulate(k) for _ in range(100)] for k in ("poisson", "realdepth")}
rs = stats(real)
lines = ["set\tn\tmedian\tsd_0.3-0.7\tfrac_VAF<0.2\tfrac_VAF>=0.7\tKS_to_real"]
lines.append(f"real_matched\t{rs['n']}\t{rs['median']:.3f}\t{rs['sd_truncal_peak']:.4f}\t{rs['frac_lt_0.2']:.4f}\t{rs['frac_ge_0.7']:.4f}\t0")
for k, sims in reps.items():
    S = [stats(v) for v in sims]; K = [ks(real, v) for v in sims]
    m = lambda key: st.mean(s[key] for s in S)
    lines.append(f"sim_{k}_mean100\t{m('n'):.0f}\t{m('median'):.3f}\t{m('sd_truncal_peak'):.4f}\t{m('frac_lt_0.2'):.4f}\t{m('frac_ge_0.7'):.4f}\t{st.mean(K):.3f}")
lines.append(f"real_depth_VMR\t{st.pvariance([d for _,_,d in matched])/mean_depth:.2f}\tmean_depth\t{mean_depth:.1f}")
lines.append(f"unlabeled_none\t{len(unlabeled)}\tmedian_VAF\t{st.median(v for _, v, _ in unlabeled):.3f}\tfrac_lt_0.2\t{sum(v < 0.2 for _, v, _ in unlabeled) / len(unlabeled):.3f}")
(out / "summary.tsv").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

# figure
fig, axes = plt.subplots(1, 3, figsize=(20, 7.5), dpi=130, gridspec_kw=dict(width_ratios=[1.5, 1.5, 1.15]))
fig.patch.set_facecolor("white")
fig.subplots_adjust(left=0.05, right=0.985, top=0.78, bottom=0.13, wspace=0.25)
fig.suptitle("把 HG008 的樹給 diplosim 的計數模型：模擬的 VAF 和真實 HG008 接近嗎？", fontsize=21, weight="bold", x=0.05, ha="left")
fig.text(0.05, 0.875, f"只用有分支標記的 {len(real):,} 個 SNV（trunk 3,845＋other_clade 182 當 CCF 1；L111 136、L48 5、L16 2）。模擬各 100 次，套用同樣的偵測門檻。這是 O6 的例外，只檢查計數層。",
         fontsize=12.5, color="#374151")
def hist(v):
    c = [0] * 40
    for x in v: c[min(int(x * 40), 39)] += 1
    return [k / len(v) for k in c]
xs = [b + 0.0125 for b in BINS[:-1]]
for ax, k, col, title in ((axes[0], "poisson", SIM, "① diplosim 的計數模型（深度 Poisson）"),
                          (axes[1], "realdepth", SIM2, "② 深度改用每個 SNV 的真實深度")):
    H = [hist(v) for v in reps[k]]
    lo = [sorted(h[i] for h in H)[5] for i in range(40)]; hi = [sorted(h[i] for h in H)[94] for i in range(40)]
    ax.fill_between(xs, lo, hi, step="mid", color=col, alpha=0.3, label="模擬 100 次的 5–95%")
    ax.step(xs, hist(real), where="mid", color=REAL, lw=2.6, label="真實 HG008（同一批 SNV）")
    ax.set_xlim(0, 1); ax.set_xlabel("VAF", fontsize=13); ax.set_ylabel("SNV 比例（每格 0.025）", fontsize=12)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.legend(fontsize=11.5, frameon=False, loc="upper left"); ax.tick_params(labelsize=11)
    S = [stats(v) for v in reps[k]]
    ax.set_title(f"{title}\n主峰寬度（0.3–0.7 的 SD）：真實 {rs['sd_truncal_peak']:.3f}，模擬 {st.mean(s['sd_truncal_peak'] for s in S):.3f}", fontsize=13.5, loc="left", weight="bold")
ax = axes[2]
ax.hist([v for _, v, _ in unlabeled], bins=BINS, color=GREY, edgecolor="white")
ax.set_xlim(0, 1); ax.set_xlabel("VAF", fontsize=13)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title(f"③ 沒有分支標記的 {len(unlabeled):,} 個 SNV\n（不在 8 株名單，沒放進模擬）", fontsize=13.5, loc="left", weight="bold")
fig.text(0.05, 0.02, "計數公式照 diplosim/src/sequencing.rs:144-151。真實：/bip8_disk/boyu114/hg008_haploclone/input/data.tsv、labels.tsv；CCF：119 顆單細胞。",
         fontsize=10.5, color="#6B7280")
fig.savefig(out / "hg008_tree_counts.png")
