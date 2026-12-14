"""12-09 deck pages 9-11: A1 (new vs old simulator, CN on, HP layer) - figures only.

User 2026-12-07: 先做 A1，三組用同一套 CN 參數，做好後直接視覺化到報告中，圖片為主、文字不要；
CN 參數用原始論文的數字，沒有就看原始資料檔.
Data: lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/ (stats.py -> hist.tsv, stats_summary.tsv; README).
CN genome fractions (README 「CN 參數」):
  HG008   NIST CNV v0.6 PASS (lab_report/hg008_tree/2026-10-25_hg008_truth_tree_plausibility/tables/cn_class_genome.tsv)
  HCC1395 ASCAT 5kHz segments, autosomes (lab_report/hcc1395/2026-10-30_ascat_hcc1395_5khz/tables/HCC1395_5khz.segments.txt)
  COLO829 Sohn 2026: 78% genome with sCNV (paper); LOH 765 Mb = 2 copies 471 + 3-4 copies 294 Mb
          (lab_report/hp_snv_ratio/2026-11-06_colo829_loss_events/README.md, ONT R10 batch), genome 2,875 Mb.
Palette validated with the dataviz validator (sources: all-pairs pass with CVD warn 7.1 -> direct labels;
CN states: all pass).
"""
import csv
from collections import defaultdict
from pathlib import Path

import slidekit
from slidekit import S, page, write_page

A1 = Path(__file__).resolve().parents[2] / "lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer"
SRC_C = {"diplosim": "#2C5F9E", "HG008": "#1E9BB8", "HCC1395": "#C2497A", "COLO829": "#9A7212", "CONIPHER": "#8A9A91"}
SRC_L = {"diplosim": "diplosim（新）", "CONIPHER": "CONIPHER（原版）", "HG008": "HG008 胰臟癌",
         "HCC1395": "HCC1395 乳癌", "COLO829": "COLO829 黑色素瘤"}
STATE_C = {"1+1": "#BCC7C0", "LOH：剩 1 份（1+0）": "#D9772B", "LOH copy gain（2+0、3+0…）": "#8456C4", "copy gain（2+1、1+2…）": "#2EA57F"}
CN = [("HG008", [0.434, 0.516, 0.031, 0.019]),
      ("HCC1395", [0.020, 0.028, 0.535, 0.410]),
        ("模擬用（三株平均）", [0.225, 0.181, 0.277, 0.315])]

A1_PAGES = [("a1-cn", "A1：新舊模擬器（1／4）"), ("a1-real", "A1：新舊模擬器（2／4）"),
            ("a1-vaf", "A1：新舊模擬器（3／4）"), ("a1-hp", "A1：新舊模擬器（4／4）")]
slidekit.ORDER[:] = [p for p in slidekit.ORDER if not p.startswith("a1-")] + [p for p, _ in A1_PAGES]
for pid, sec in A1_PAGES:
    slidekit.SECTIONS[pid] = sec

hist = defaultdict(list)
for r in csv.DictReader(open(A1 / "hist.tsv"), delimiter="\t"):
    hist[(r["source"], r["stat"])].append((float(r["bin_lo"]), float(r["fraction"])))


def panel(s, x0, y0, w, h, stat, sources, xlab, ymax, labels):
    """Line chart of per-SNV fractions in 0.05 bins. labels: source -> (x, y) for its direct label."""
    for k in range(5):
        y = y0 + h - h * k / 4
        s.line(x0, y, x0 + w, y, "line", 1)
        s.text(x0 - 10, y + 6, f"{ymax * k / 4:.0%}" if ymax * k / 4 else "0", "s", "end", "ink2")
    for k in range(6):
        x = x0 + w * k / 5
        s.text(x, y0 + h + 28, f"{k / 5:.1f}", "s", "middle", "ink2")
    s.line(x0, y0 + h, x0 + w, y0 + h, "ink2", 2)
    s.text(x0 - 60, y0 - 14, "SNV 比例", "s", "start", "ink2")
    s.text(x0 + w / 2, y0 + h + 60, xlab, "b", "middle", "ink")
    for src in sources:
        pts = hist[(src, stat)]
        xy = " ".join(f"{x0 + w * (lo + 0.025):.1f},{y0 + h - h * min(f, ymax) / ymax:.1f}" for lo, f in pts)
        dash = ' stroke-dasharray="8 6"' if src == "CONIPHER" else ""
        width = 4 if src in ("diplosim", "CONIPHER") else 3
        s.raw(f'<polyline points="{xy}" fill="none" stroke="{SRC_C[src]}" stroke-width="{width}" '
              f'stroke-linejoin="round" stroke-linecap="round"{dash}/>')
    for src, (lx, ly) in labels.items():
        s.raw(f'<rect x="{lx - 4}" y="{ly - 9}" width="22" height="5" rx="2" fill="{SRC_C[src]}"/>')
        s.text(lx + 24, ly, SRC_L[src], "s", "start", "ink")


# ---------------------------------------------------------------- page 9: CN parameters
s = S("a1-cn", 1200, 380)
LX = 250
x = LX - 120   # user 2026-12-07: legend names both LOH kinds
for name, c in STATE_C.items():
    s.raw(f'<rect x="{x}" y="14" width="26" height="22" rx="4" fill="{c}"/>')
    s.text(x + 34, 32, name, "b", "start", "ink")
    x += 34 + slidekit.lib.width(name, slidekit.SIZES["b"]) + 36
BW = 900
for i, (name, fr) in enumerate(CN):
    y = 80 + i * 110
    bold = name.startswith("模擬")
    if bold:
        s.rect(4, y - 16, 1192, 96, "hl", None, r=12, op=0.6)
    s.text(LX - 20, y + 40, name, "b", "end", "ink")
    x = LX
    for (st, c), f in zip(STATE_C.items(), fr):
        if f <= 0:
            continue
        wseg = BW * f
        s.raw(f'<rect x="{x:.1f}" y="{y}" width="{max(wseg - 2, 1):.1f}" height="64" rx="4" fill="{c}"/>')
        if wseg > 70:
            s.text(x + wseg / 2, y + 40, f"{f:.0%}", "b", "middle", "ink")
        x += wseg
TITLE9 = "細胞株的拷貝數狀態差很多，模擬用三株的平均"
NOTES9 = ("這頁是 A1 用的拷貝數參數。三株細胞的基因組裡，各種拷貝數狀態占多少比例：灰色是正常的 1+1；橘色和紫色都是 LOH，也就是一條 HP 整段不見，橘色剩下那條只有 1 份（1+0），紫色是 LOH copy gain，剩下那條複製成 2 份以上（2+0、3+0…）；綠色是沒有 LOH 的 copy gain（2+1、1+2…）。"
          "兩株差很多：HG008 一半是 1+0，HCC1395 大多是 LOH 後再複製或 gain。報告先拿掉 COLO829（它的公開資料沒有總 VAF），但模擬用的平均是在拿掉之前算的，含 COLO829。依使用者決定三組用同一套參數，所以取三株的平均，"
          "換成模擬器參數是 prop_pos_lost 0.458、prop_pos_gained 0.315、1+0 對 cnLOH 2 比 3。三株都沒有逐狀態的論文數字，HG008 用 NIST CNV、HCC1395 用 ASCAT、COLO829 用論文的 78% 加上 ONT 的 LOH 分析。"
          "CONIPHER 沒有同位置第二次 CNA，所以兩個模擬器都不開，LOH 後再 gain 的狀態用 cnLOH 代替。")
write_page("a1-cn", page("a1-cn", TITLE9, s, notes=NOTES9))

# ---------------------------------------------------------------- page 10: real VAF by CN state
# User 2026-12-07: 先說明 COLO829、HCC1395、HG008 的 VAF 圖比例，插入第九頁後面.
byc = defaultdict(dict)
for r in csv.DictReader(open(A1 / "vaf_by_cn.tsv"), delimiter="\t"):
    byc[(r["dataset"], r["group"])][float(r["bin_lo"])] = float(r["fraction"])
COLO_C = {"CN1": "#9ECAE1", "CN2": "#4292C6", "CN3": "#2171B5", "CN4": "#08306B"}
COLO_L = {"CN1": "1 份", "CN2": "2 份", "CN3": "3 份", "CN4": "≥ 4 份"}
STATE_KEY = dict(zip(["1+1", "LOH1", "LOH2", "gain"], STATE_C.values()))
s = S("a1-real", 1200, 566)


def stacked(x0, y0, w, h, ds, groups, colors, ymax, title, xlab):
    s.text(x0 + w / 2, y0 - 22, title, "h", "middle", "ink")
    for k in range(5):
        y = y0 + h - h * k / 4
        s.line(x0, y, x0 + w, y, "line", 1)
        s.text(x0 - 8, y + 6, f"{ymax * k / 4:.0%}" if k else "0", "s", "end", "ink2")
    bw = w / 20
    for b in range(20):
        lo, base = b / 20, 0.0
        for g in groups:
            f = byc[(ds, g)].get(round(lo, 2), 0.0)
            if f <= 0:
                continue
            hh = h * f / ymax
            top = y0 + h - h * (base + f) / ymax
            s.raw(f'<rect x="{x0 + b * bw + 1:.1f}" y="{top:.1f}" width="{bw - 2:.1f}" height="{max(hh - 1, 0.5):.1f}" fill="{colors[g]}"/>')
            base += f
    s.line(x0, y0 + h, x0 + w, y0 + h, "ink2", 2)
    for k in (0, 0.5, 1):
        s.text(x0 + w * k, y0 + h + 26, f"{k:g}", "s", "middle", "ink2")
    s.text(x0 + w / 2, y0 + h + 56, xlab, "b", "middle", "ink")


ST = ["1+1", "LOH1", "LOH2", "gain"]
stacked(90, 130, 450, 320, "HG008", ST, STATE_KEY, 0.24, "HG008 胰臟癌", "總 VAF")
stacked(690, 130, 450, 320, "HCC1395", ST, STATE_KEY, 0.24, "HCC1395 乳癌", "總 VAF")
x = 70   # user 2026-12-07: COLO829 removed from the report (no total VAF)
for name, c in STATE_C.items():
    s.raw(f'<rect x="{x}" y="14" width="24" height="20" rx="4" fill="{c}"/>')
    s.text(x + 30, 31, name, "s", "start", "ink")
    x += 30 + slidekit.lib.width(name, slidekit.SIZES["s"]) + 28
TITLE_R = "兩株的 VAF 形狀由拷貝數決定"
NOTES_R = ("這頁先說明兩株真實細胞的 VAF 分布長什麼樣、為什麼長這樣。每根柱子是落在這個 VAF 區間的 SNV 占全部的比例，顏色是 SNV 所在位置的拷貝數狀態。"
           "HG008 有兩個峰：0.5 左右主要是 1+1 的灰色，主幹突變在兩條 HP 之一，各占一半；1 附近是 LOH 剩 1 份的橘色，另一條 HP 不見了，所以 VAF 是 1。0.5 附近也有一些橘色，原因還沒查，可能是 subclone，或 p23 這批的拷貝數和 NIST 標的不同。"
           "HCC1395 的 SNV 幾乎都在 LOH copy gain 或 gain 的位置，份數多、組合多，所以 VAF 散在 0.2 到 1 之間。"
                      "HG008 的 SNV 數 9,840，HCC1395 25,588；只算 alt 至少 3 條、而且確定在一條 HP 上的 SNV。")
write_page("a1-real", page("a1-real", TITLE_R, s, notes=NOTES_R))

# ---------------------------------------------------------------- page 11: total VAF
s = S("a1-vaf", 1200, 520)
YM = 0.24
panel(s, 80, 40, 470, 370, "vaf", ["CONIPHER", "diplosim"], "總 VAF", YM,
      {"diplosim": (330, 60), "CONIPHER": (330, 92)})
panel(s, 700, 40, 470, 370, "vaf", ["diplosim", "HG008", "HCC1395"], "總 VAF", YM,
      {"diplosim": (950, 60), "HG008": (950, 92), "HCC1395": (950, 124)})
s.text(315, 24, "新 vs 原版", "h", "middle", "ink")
s.text(935, 24, "新 vs 真實", "h", "middle", "ink")
TITLE10 = "總 VAF：新舊兩個模擬器的曲線幾乎重疊"
NOTES10 = ("左邊是兩個模擬器用同一套拷貝數參數，各跑 100 次，每個 SNV 的總 VAF 分布：實線是 diplosim，虛線是 CONIPHER，兩條幾乎重疊，中位數 0.43 比 0.42。"
           "這是預期的，因為 diplosim 的樹、深度和 alt 都照 CONIPHER 產生，HP 只是之後再拆。右邊拿 diplosim 和兩株真實細胞比：HG008 的總 VAF 集中在 0.5 和 1，"
           "HCC1395 和模擬接近，中位數 0.42 比 0.43。只算 alt 至少 3 條的 SNV。")
write_page("a1-vaf", page("a1-vaf", TITLE10, s, notes=NOTES10))

# ---------------------------------------------------------------- page 11: HP layer
s = S("a1-hp", 1200, 566)
YM2 = 0.6
panel(s, 80, 40, 470, 360, "hvaf", ["diplosim", "HG008", "HCC1395"], "hVAF：SNV 那條 HP 的 VAF", 0.8,
      {"diplosim": (100, 70), "HG008": (100, 102), "HCC1395": (100, 134)})
panel(s, 700, 40, 470, 360, "share_x", ["diplosim", "HG008", "HCC1395"], "SNV 那條 HP 占的深度", 0.6,
      {"diplosim": (720, 70), "HG008": (720, 102), "HCC1395": (720, 134)})
s.rect(380, 512, 440, 40, "on", "line2", r=20, sw=2, dash=True)
s.raw(f'<line x1="400" y1="532" x2="440" y2="532" stroke="{SRC_C["CONIPHER"]}" stroke-width="4" stroke-dasharray="8 6"/>')
s.text(452, 539, "CONIPHER：沒有 HP 輸出", "b", "start", "ink2")
TITLE11 = "HP 層：只有 diplosim 能比；HG008 的 hVAF 多半是 1"
NOTES11 = ("這頁是只有新版 diplosim 才有的 HP 層統計，CONIPHER 沒有 HP 輸出，所以不能比。左邊是 hVAF，也就是 SNV 所在那條 HP 上的 VAF；右邊是那條 HP 占這個位置總深度的比例。"
           "模擬的 hVAF 分布很寬，中位數 0.75；HCC1395 接近，0.78；HG008 大多是 1，中位數 1.0。右邊 HG008 有一群在 0.5 左右，對應 1+1 區，另一群在 1，對應只剩一條的 LOH 區。"
           "細胞株幾乎都是主幹突變，模擬設定一半 SNV 在 subclone，所以 hVAF 的差別主要來自樹和主幹比例，不只是拷貝數。")
write_page("a1-hp", page("a1-hp", TITLE11, s, notes=NOTES11))
print("ORDER", slidekit.ORDER)
