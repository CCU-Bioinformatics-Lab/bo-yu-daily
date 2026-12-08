"""12-02 deck page 6 (real-data): truncal fraction differs by cancer type; it is a range, not a fixed value.

Redesigned 2026-11-28 (user: show only each cancer type's range, say min-to-max range, not a fixed value).
Data read from file (no retyped PCAWG numbers):
  lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/truncal_by_histology_nrpcc10.tsv
  (my re-analysis of the open PCAWG table; uncorrected observed values; nrpcc >= 10; last row ALL).
Notes only (not drawn): TRACERx lung median 0.69, IQR 0.49-0.83
  (research/literature/surveys/truncal_fraction_2026-11-21/summary.md item 3);
  long read: research/literature/surveys/truncal_fraction_sc_longread_2026-11-27/summary.md.
Previous version: scratchpad gen_real_data.before_simple.py.
"""
import csv
from pathlib import Path

from slidekit import S, page, write_page, lib, SIZES

HERE = Path(__file__).resolve().parent
TSV = HERE.parents[1] / "lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/truncal_by_histology_nrpcc10.tsv"
rows = {r["histology"]: r for r in csv.DictReader(open(TSV), delimiter="\t")}
ALL = rows["ALL"]
N_TYPES = len(rows) - 1
N_SAMPLES = int(ALL["n"])
P10, P90, MED = float(ALL["p10"]), float(ALL["p90"]), float(ALL["median"])

PICK = {  # representative types (all n >= 10), Chinese short names
    "CNS-PiloAstro": "毛狀星細胞瘤", "Prost-AdenoCA": "前列腺癌", "Lymph-CLL": "慢性淋巴白血病",
    "Lung-AdenoCA": "肺腺癌", "Breast-AdenoCA": "乳癌", "Panc-AdenoCA": "胰臟腺癌",
    "ColoRect-AdenoCA": "大腸癌", "Kidney-RCC.clearcell": "腎透明細胞癌", "Liver-HCC": "肝癌",
    "Lung-SCC": "肺鱗癌", "Skin-Melanoma": "黑色素瘤",
}
picked = sorted((rows[k] for k in PICK), key=lambda r: float(r["median"]))
assert all(int(r["n"]) >= 10 for r in picked)
N_PICKED_SAMPLES = sum(int(r["n"]) for r in picked)

W, H = 1200, 510
s = S("real-data", W, H)
X0, X1 = 230, 1170                 # axis 0 .. 1


def X(v):
    return X0 + (X1 - X0) * float(v)


R0, STEP = 106, 31                 # row centres
ROW_LAST = R0 + STEP * (len(picked) - 1)
BAND_TOP, BAND_BOT = 52, ROW_LAST + 20
AY = BAND_BOT + 4                  # axis line

# whole-PCAWG P10-P90 band and its headline ------------------------------------------------------------------
s.rect(X(P10), BAND_TOP, X(P90) - X(P10), BAND_BOT - BAND_TOP, "hl", r=6, op=0.75)
head = f"{P10:.2f} – {P90:.2f}：是範圍，不是固定值"
s.text((X(P10) + X(P90)) / 2, 38, head, "big", "middle", "ink")

# old fixed value 0.5: thin dashed line, two-word label
s.line(X(0.5), BAND_TOP + 30, X(0.5), AY, c="mut", sw=2, dash=True, op=0.8)
s.text(X(0.5) - 8, BAND_TOP + 24, "舊 0.5", "s", "end", "mut")

# one row per cancer type: P10-P90 line + median dot --------------------------------------------------------
for i, r in enumerate(picked):
    y = R0 + STEP * i
    s.text(0, y + 7, PICK[r["histology"]], "t", "start", "ink")
    s.line(X(r["p10"]), y, X(r["p90"]), y, c="c5", sw=8)
    s.circle(X(r["median"]), y, 9, "ink", "on", 2.5)

# axis ----------------------------------------------------------------------------------------------------------
s.line(X0, AY, X1, AY, c="ink2", sw=2)
for v in (0, 0.2, 0.4, 0.6, 0.8, 1.0):
    s.line(X(v), AY, X(v), AY + 8, c="ink2", sw=2)
    s.text(X(v), AY + 30, f"{v:.1f}", "n", "middle", "ink2")
s.text((X0 + X1) / 2, AY + 62, "truncal 比例", "b", "middle", "ink")

# legend (left) and source (right), one line --------------------------------------------------------------------
LY = AY + 62
s.line(0, LY - 6, 34, LY - 6, c="c5", sw=8)
s.text(44, LY, "＝P10–P90", "s", "start", "ink2")
lx = 44 + lib.width("＝P10–P90", SIZES["s"]) + 18
s.circle(lx + 9, LY - 6, 9, "ink", "on", 2.5)
s.text(lx + 24, LY, "＝中位數", "s", "start", "ink2")
s.text(W, LY, "PCAWG，short read", "s", "end", "mute")

TITLE = "truncal 比例：每種癌都不一樣，是一個範圍"
lo, hi = picked[0], picked[-1]
NOTES = (f"結論：truncal 比例不是固定值，是一個範圍。"
         f"資料是 PCAWG，{N_TYPES} 個癌別、{N_SAMPLES:,} 個樣本；這頁列 {len(picked)} 個癌別。"
         "數字是我用公開表重算的，是再分析、未校正，不是作者結論。"
         "每條線是一個癌別的 P10 到 P90，黑點是中位數。"
         f"最低是{PICK[lo['histology']]}，中位數 {float(lo['median']):.2f}；"
         f"最高是{PICK[hi['histology']]}，中位數 {float(hi['median']):.2f}。"
         f"全部樣本合起來，P10 到 P90 是 {P10:.2f} 到 {P90:.2f}，中位數 {MED:.2f}。"
         "TRACERx 肺癌中位數 0.69，IQR 0.49 到 0.83。"
         "這些都是 short read，只當參數來源。"
         "long read 只找到單一腫瘤，約 0.6：小鼠黑色素瘤 0.62（論文），HG008 0.62 到 0.66（實測）。"
         f"週會方案：diplosim 改成在 {P10:.2f} 到 {P90:.2f} 之間隨機，不再固定 0.5。這還沒決定。")
print("notes chars", len(NOTES))
write_page("real-data", page("real-data", TITLE, s, notes=NOTES))
