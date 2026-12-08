"""12-02 deck page 10 (subclone-evidence): real data, more subclones -> lower truncal fraction (user 2026-11-28).

User: 「照草圖做第十頁，先不加liu 2020」. Three small panels side by side, shared y axis 0-1, each with its own x axis
in the data set's own grouping (TRACERx 0-2 / 3-5 / ... cannot share PCAWG's 0 / 1 / 2 / 3+ axis).
Only text on the figure: axis names, tick numbers, data set name, sample size, rho, and a tiny "short read，再分析".
All numbers are read from files [re-analysis, not author conclusions]:
  PCAWG    lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/ratio_by_subclones.tsv (A, all);
           overall rho computed here from the open PCAWG table with tools/pcawg_truncal_vs_subclones.py
           (same filter: preferred, nrpcc >= 10; raw num_subclones vs clonal fraction).
  TCGA     lab_report/sim_vs_real/2026-11-28_tcga_raynaud_truncal_vs_subclones/clonal_by_clones.tsv + spearman.tsv.
           Raynaud's clone count includes the clonal root, so subclones = clones - 1 (1..5+ -> 0..4+).
  TRACERx  lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/truncal_by_subclones.tsv + spearman.tsv.
  Liu 2020 (user 2026-11-28: 「Liu 的腫瘤間相關，ρ −0.55 也放上統計圖，放第十頁」) between-tumour view, recomputed
           here with tools/liu2020_truncal_vs_subclones.py load() and the same rule as its between_sample.tsv:
           per tumour (>= 10 valid pipelines) mean clones and mean clonal fraction. Clones include the clonal
           root, so mean subclones = mean clones - 1. Grouping fixed before looking: round half up to an integer,
           groups 0 / 1 / 2 / 3+; a group with n < 10 is not drawn. Points = group medians.
           Writes lab_report/.../2026-11-28_liu2020_truncal_vs_subclones/between_tumour_by_subclones.tsv.
"""
import csv
import importlib.util
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from slidekit import S, page, write_page

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LAB = ROOT / "lab_report/sim_vs_real"
PCAWG_TABLE = Path("/big8_disk/boyu114/benchmark_data/PCAWG/icgc25k_open/evolution_and_heterogeneity/"
                   "icgc_sample_annotations_summary_table.txt")
sys.path.insert(0, str(ROOT / "tools"))
import pcawg_truncal_vs_subclones as pcawg_tool  # noqa: E402


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def rho_row(rows, **kw):
    hit = [r for r in rows if all(r[k] == v for k, v in kw.items())]
    assert len(hit) == 1, kw
    return float(hit[0]["rho"])


# PCAWG -----------------------------------------------------------------------------------------------------------
d = LAB / "2026-11-28_pcawg_truncal_vs_subclones"
pc = [r for r in tsv(d / "ratio_by_subclones.tsv") if r["analysis"] == "A" and r["stratum"] == "all"]
assert [r["subclones"] for r in pc] == ["0", "1", "2", "3+"]
prow = pcawg_tool.load(PCAWG_TABLE)
P_RHO = pcawg_tool.pearson(pcawg_tool.ranks([r["ns"] for r in prow]), pcawg_tool.ranks([r["ratio"] for r in prow]))
assert len(prow) == sum(int(r["n"]) for r in pc)
P_HIST = tsv(d / "within_histology_spearman.tsv")
P_HIST_NEG = sum(float(r["rho_subclones_vs_ratio"]) < 0 for r in P_HIST)

# TCGA (Raynaud): clones include the clonal root -> subclones = clones - 1 -------------------------------------------
d = LAB / "2026-11-28_tcga_raynaud_truncal_vs_subclones"
tc = [r for r in tsv(d / "clonal_by_clones.tsv") if r["stratum"] == "all"]
assert [r["clones"] for r in tc] == ["1", "2", "3", "4", "5+"]
T_LAB = ["0", "1", "2", "3", "4+"]
tsp = tsv(d / "spearman.tsv")
T_RHO = rho_row(tsp, subset="all", x="clones", y="truncal", controls="-")
T_PART = rho_row(tsp, subset="all", x="clones", y="truncal", controls="rms+tot+purity")
T_TYPES = tsv(d / "within_type_spearman.tsv")
T_TYPES = [r for r in T_TYPES if r["y"] == "truncal"]
T_TYPES_NEG = sum(float(r["rho"]) < 0 for r in T_TYPES)

# TRACERx421 ------------------------------------------------------------------------------------------------------
d = LAB / "2026-11-28_tracerx_truncal_vs_subclones"
tx = [r for r in tsv(d / "truncal_by_subclones.tsv") if r["stratum"] == "all"]
X_LAB = [r["subclones"].replace("-", "–") for r in tx]
xsp = tsv(d / "spearman.tsv")
X_RHO = rho_row(xsp, subset="all", x="nsub", y="truncal", controls="-")
X_REG = rho_row(xsp, subset="all", x="nsub", y="truncal", controls="regions")
X_ALL = rho_row(xsp, subset="all", x="nsub", y="truncal", controls="regions+purity+tmb")

# Liu 2020 between tumours ------------------------------------------------------------------------------------------
LIU_IN = Path("/big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability/tsv_single")
d = LAB / "2026-11-28_liu2020_truncal_vs_subclones"
_spec = importlib.util.spec_from_file_location("liu", ROOT / "tools/liu2020_truncal_vs_subclones.py")
liu = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(liu)
L_MIN_N = 10


def liu_between():
    """Per tumour mean subclones (= mean clones - 1) and mean clonal fraction, grouped 0 / 1 / 2 / 3+."""
    by = defaultdict(list)
    for r in liu.load(LIU_IN):
        by[r["sample"]].append(r)
    means = [(statistics.fmean(x["clones"] for x in g) - 1, statistics.fmean(x["frac"] for x in g))
             for g in by.values() if len(g) >= 10]          # same rule as between_sample.tsv
    rho = liu.tx.pearson(liu.tx.ranks([a for a, _ in means]), liu.tx.ranks([b for _, b in means]))
    groups = defaultdict(list)
    for sc, fr in means:
        k = math.floor(sc + 0.5)
        groups["3+" if k >= 3 else str(k)].append(fr)
    out = []
    for g in ("0", "1", "2", "3+"):
        v = groups[g]
        out.append({"subclones": g, "n": len(v), "median": statistics.median(v) if v else None,
                    "drawn": len(v) >= L_MIN_N})
    with open(d / "between_tumour_by_subclones.tsv", "w") as f:
        f.write("subclones_rounded\tn_tumours\tmedian_clonal_frac\tdrawn_on_slide\n")
        for r in out:
            med = f"{r['median']:.3f}" if r["median"] is not None else "NA"
            f.write(f"{r['subclones']}\t{r['n']}\t{med}\t{'yes' if r['drawn'] else 'no (n<10)'}\n")
    return len(means), rho, out


L_N, L_RHO, L_GROUPS = liu_between()
assert abs(L_RHO - rho_row(tsv(d / "between_sample.tsv"), subset="between_sample_means")) < 5e-4, L_RHO
assert L_N == int(tsv(d / "between_sample.tsv")[0]["n"])
L_WITHIN = float([r for r in tsv(d / "within_sample.tsv")
                  if r["pipelines"] == "all_pipelines" and r["y"] == "frac"][0]["pooled_within_rho"])
L_DRAW = [r for r in L_GROUPS if r["drawn"]]
print("Liu between:", L_N, f"{L_RHO:.3f}", [(r["subclones"], r["n"], round(r["median"], 3)) for r in L_GROUPS])

# Single cell (user 2026-11-30: 「把單細胞結果加到第十頁，只能有數字和圖片」) --------------------------------------
# Clones are counted directly from single cells (not bulk VAF clustering). Same drawing rule as Liu: n < 10 not drawn.
# User 2026-11-30: 「你要改成subclones數一同比較」 -> both x axes converted to subclone counts (main clone not counted):
# Morita 2020: y = bulk truncal fraction (independent bulk VAF). Lab report def2: only leaves are clones, the chain
#   before the first branch is the trunk. Linear tree (K2 = 1) = main clone only -> 0 subclones; branched tree ->
#   every leaf is a subclone -> K2. A branched tree has >= 2 leaves, so there is no "1" group. Groups 0 / 2 / 3+.
#   Monotone in K2, so rho is unchanged.
# Miles 2020: y = single-cell truncal fraction (driver panel). K counts every mutant clone incl. the main clone
#   (like Raynaud's clone count) -> subclones = K - 1; lab report bins shifted by 1 (1/2/3-4/5-8/9+ -> 0/1/2-3/4-7/8+).
d = LAB / "2026-11-28_morita2020_sc_truncal_vs_clones"
_mo = defaultdict(list)
for r in tsv(d / "per_patient.tsv"):
    if r["bulk_truncal"] != "":
        k2 = int(r["K2"])
        _mo["0" if k2 == 1 else ("3+" if k2 >= 3 else "2")].append(float(r["bulk_truncal"]))
MO_ALL = [(g, len(_mo[g]), statistics.median(_mo[g])) for g in ("0", "2", "3+")]
MO = [x for x in MO_ALL if x[1] >= L_MIN_N]
MO_N = sum(len(v) for v in _mo.values())
_msp = tsv(d / "spearman.tsv")
MO_RHO = float([r for r in _msp if r["test"] == "C: bulk_truncal vs sc K2"][0]["rho"])
MO_PART = float([r for r in _msp if r["test"] == "C: partial bulk_truncal vs sc K2 | n_mut"][0]["rho"])
assert MO_N == int([r for r in _msp if r["test"] == "C: bulk_truncal vs sc K2"][0]["n"])
d = LAB / "2026-11-28_miles2020_sc_truncal_vs_clones"
SHIFT = {"1": "0", "2": "1", "3-4": "2–3", "5-8": "4–7", "9+": "8+"}
MI_ALL = [(SHIFT[r["bin"]], int(r["n"]), float(r["median"]))
          for r in tsv(d / "truncal_by_clones.tsv") if r["clone_def"] == "K"]
MI = [x for x in MI_ALL if x[1] >= L_MIN_N]
MI_N = sum(x[1] for x in MI_ALL)
_isp = tsv(d / "spearman.tsv")
MI_RHO = float([r for r in _isp if r["test"] == "A: truncal vs K (all samples)"][0]["rho"])
MI_PART = float([r for r in _isp if r["test"] == "B: partial truncal vs K | n_mut, n_cells"][0]["rho"])
print("Morita:", MO_N, MO_RHO, MO_ALL); print("Miles:", MI_N, MI_RHO, MI_ALL)

PANELS = [
    ("PCAWG", sum(int(r["n"]) for r in pc), P_RHO, [r["subclones"] for r in pc], [float(r["median"]) for r in pc], "c5"),
    ("TCGA", sum(int(r["n"]) for r in tc), T_RHO, T_LAB, [float(r["median_clonal_frac"]) for r in tc], "c6"),
    ("TRACERx", sum(int(r["n"]) for r in tx), X_RHO, X_LAB, [float(r["median_truncal"]) for r in tx], "ink"),
    ("Liu 2020", L_N, L_RHO, [r["subclones"] for r in L_DRAW], [r["median"] for r in L_DRAW], "c2"),
    ("Morita", MO_N, MO_RHO, [g for g, _, _ in MO], [m for _, _, m in MO], "c1"),
    ("Miles", MI_N, MI_RHO, [g for g, _, _ in MI], [m for _, _, m in MI], "c3"),
]
N_BULK = 4                          # panels 0-3 bulk, 4-5 single cell; all x axes = subclone count


def fmt_rho(v):
    return f"ρ = {v:.2f}".replace("-", "−")


# drawing ---------------------------------------------------------------------------------------------------------
W, H = 1200, 505
s = S("subclone-evidence", W, H)
TOP, BOT = 80, 400                 # y = 1.0 at TOP, 0.0 at BOT
GAP, SC_GAP, LEFT, RIGHT = 22, 58, 78, 1190   # gap; wider gap + divider before the single-cell panels
# panel width: room for its tick labels and for the rho text, scaled to fit the row
import lib  # noqa: E402  (site helper, already on sys.path via slidekit)
need = [max(len(p[3]) * (max(lib.width(l, 18) for l in p[3]) + 16), lib.width(fmt_rho(p[2]), 22) + 12)
        for p in PANELS]
avail = RIGHT - LEFT - GAP * (len(PANELS) - 2) - SC_GAP
PWS = [w * avail / sum(need) for w in need]


def Y(v):
    return BOT - (BOT - TOP) * v


# shared y axis (left of panel 1), rotated name
for v in (0, 0.5, 1.0):
    s.text(LEFT - 12, Y(v) + 8, f"{v:.1f}", "n", "end", "ink2")
s.raw(f'<g transform="translate(22,{(TOP + BOT) / 2:.1f}) rotate(-90)">'
      '<text x="0" y="0" class="b" text-anchor="middle">truncal 比例</text></g>')

x0 = LEFT
spans = []
for i, (name, n, rho, labs, meds, col) in enumerate(PANELS):
    if i == N_BULK:
        mid = x0 - GAP + SC_GAP / 2
        s.raw(f'<line x1="{mid:.1f}" y1="8" x2="{mid:.1f}" y2="{H - 30}" '
              'style="stroke:var(--line2);stroke-width:2;stroke-dasharray:6 6"/>')
        x0 = x0 - GAP + SC_GAP
    PW = PWS[i]
    x1 = x0 + PW
    spans.append((x0, x1))
    for v in (0.5, 1.0):
        s.line(x0, Y(v), x1, Y(v), c="line", sw=1.5)
    s.line(x0, TOP - 6, x0, BOT, c="ink2", sw=2)
    s.line(x0, BOT, x1, BOT, c="ink2", sw=2)
    # title: name and rho (user 2026-11-30: sample sizes removed from the figure; kept in notes), above the plot so no line crosses them
    s.text(x0, 24, name, "h", "start", col)
    s.text(x0, 54, fmt_rho(rho), "h", "start", col)
    k = len(labs)
    step = PW / k
    xs = [x0 + step * (j + 0.5) for j in range(k)]
    for x, lab in zip(xs, labs):
        s.line(x, BOT, x, BOT + 8, c="ink2", sw=2)
        s.text(x, BOT + 34, lab, "n", "middle", "ink2")
    pts = " ".join(f"{x:.1f},{Y(m):.1f}" for x, m in zip(xs, meds))
    s.raw(f'<polyline points="{pts}" style="fill:none;stroke:var(--{col});stroke-width:6;'
          'stroke-linejoin:round;stroke-linecap:round"/>')
    for x, m in zip(xs, meds):
        s.circle(x, Y(m), 11, col, "on", 3)
    x0 = x1 + GAP

# one shared x axis name; a small cell cluster marks the single-cell panels
s.text((spans[0][0] + spans[-1][1]) / 2, BOT + 78, "subclone 數", "b", "middle", "ink")
c_mid = (spans[N_BULK][0] + spans[-1][1]) / 2
for dx, dy, cc in ((-10, -6, "c1"), (10, -6, "c2"), (0, 10, "c3")):
    s.circle(c_mid + dx, BOT + 72 + dy, 9, cc, "on", 2)
s.text(0, H - 4, "short read，再分析", "s", "start", "mute")

TITLE = "真實資料：subclone 越多，truncal 比例越低"
N_P, N_T, N_X, N_L = (p[1] for p in PANELS[:N_BULK])
NOTES = (
    "結論：四份公開資料用同一個統計方法，也就是 subclone 數和 truncal 比例的 Spearman 相關，都是負相關："
    "subclone 越多，truncal 比例越低。"
    f"PCAWG {N_P:,} 個樣本，ρ {P_RHO:.2f}；TCGA {N_T:,} 個，ρ {T_RHO:.2f}；TRACERx {N_X} 個腫瘤，ρ {X_RHO:.2f}；"
    f"Liu 2020 是前列腺癌，293 個腫瘤中 {N_L} 個有足夠的分析流程，每個腫瘤把最多 20 種分析流程的結果取平均，"
    f"這是腫瘤之間的結果，ρ {L_RHO:.2f}。"
    "點是每組的中位數。TRACERx 是多區域，subclone 數大很多，所以各自用原本的分組。"
    "TCGA 原表寫的是 clone 數，含主幹那群，這裡已減 1 換成 subclone 數。"
    f"控制其他因素後趨勢還在：PCAWG 控制偵測力、突變量後同方向，{len(P_HIST)} 個癌別 {P_HIST_NEG} 個是負相關；"
    f"TCGA 控制深度、突變量、purity 後 ρ {T_PART:.2f}，{len(T_TYPES)} 個癌別 {T_TYPES_NEG} 個是負的；"
    f"TRACERx 控制區域數後 ρ {X_REG:.2f}，再控制 purity、TMB 後{X_ALL:.2f}。"
    f"另外，Liu 2020 同一個腫瘤只換分析流程，相關更強，ρ {L_WITHIN:.2f}，代表分析方法本身也會產生這個趨勢。"
    "所以相關不等於因果。"
    f"右邊兩格是單細胞資料，clone 是用單細胞直接數的，不是從 bulk VAF 分群推的；已換成 subclone 數，不算 main clone。"
    f"Morita 2020 是 AML，{MO_N} 位病人：直線樹算 0 個 subclone，有分岔時每個末端算一個 subclone，"
    "所以沒有 1 這組；y 是同一病人獨立的 bulk truncal 比例，"
    f"ρ {MO_RHO:.2f}，控制突變數後 {MO_PART:.2f}。"
    f"Miles 2020 是骨髓腫瘤，{MI_N} 個樣本：作者的 clone 數含 main clone，減 1 換成 subclone 數，y 是單細胞的 truncal 比例，"
    f"ρ {MI_RHO:.2f}，控制突變數和細胞數後 {MI_PART:.2f}。"
    "樣本數少於 10 的組不畫。兩份都只測幾十個 driver 基因，不是全基因組，所以數值不能和左邊四格比大小，只看方向。"
    "意思是：這個相關不是 bulk 分群軟體造成的假象，但因果還是不能判定。"
    "全部都是 short read，是我們的再分析，不是作者結論。"
).replace("-0.", "負 0.")
print("notes chars", len(NOTES))
write_page("subclone-evidence", page("subclone-evidence", TITLE, s, notes=NOTES))
