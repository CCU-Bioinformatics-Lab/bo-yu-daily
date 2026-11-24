"""Page 11 (hcc1395): real HCC1395 ONT pure-tumour counts (ASCAT 1+1, 1,094 SNVs, 40x) vs diplosim fixed parameters
at 40x (20 trees). Numbers from lab_report/sim_vs_real/2026-11-21_hcc1395_vs_diplosim_1p1/per_tree_40x.tsv (實際結果).
Rule set before looking: real value inside the simulated min-max of 20 trees = same range.
HP1 share of SNVs (0.440) left off the slide: HP1/HP2 labels are arbitrary per phase block (README §解讀).
Depth median left off: aligned on purpose (40 vs 40).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 630
s = S("hcc1395", W, H)

# top: what is compared --------------------------------------------------------------------------
s.rect(0, 0, W, 78, "panel", r=12)
s.circle(34, 39, 9, "mut")
s.text(52, 33, "真實：HCC1395 ONT 純腫瘤 BAM", "b", "start", "ink")
s.text(52, 60, "copy number 1+1 的 1,094 個 SNV，深度 40×，purity 約 0.99", "s", "start", "ink2")
s.rect(630, 30, 40, 16, "panel3", r=8)
s.text(686, 33, "模擬：固定參數，深度改 40×", "b", "start", "ink")
s.text(686, 60, "20 棵樹的最小到最大；黑線＝中位數", "s", "start", "ink2")
tag(s, W - 130, 30, "實際結果", "real")

rows = [
    # label, real, sim min, sim median, sim max, axis lo, axis hi, ok
    ("VAF 中位數", 0.417, 0.237, 0.374, 0.463, 0.0, 1.0, True),
    ("VAF 第 1 四分位", 0.289, 0.026, 0.173, 0.395, 0.0, 1.0, True),
    ("HP 上 VAF ≥ 0.9 的 SNV 比例", 0.773, 0.501, 0.564, 0.978, 0.0, 1.0, True),
    ("alt 只在一條 HP 的 SNV 比例", 0.972, 1.000, 1.000, 1.000, 0.9, 1.0, False),
    ("VAF 第 3 四分位", 0.541, 0.500, 0.500, 0.526, 0.4, 0.6, False),
    ("HP1 深度比例的四分位距", 0.212, 0.100, 0.108, 0.117, 0.0, 0.3, False),
    ("深度的變異數 ÷ 平均", 5.70, 0.93, 1.00, 1.08, 0.0, 6.0, False),
]
LX, AX0, AX1 = 20, 420, 1010
Y0, RH = 118, 58
s.text(LX, Y0 - 22, "中心位置", "b", "start", "c4")
for i, (lab, real, lo, med, hi, a0, a1, ok) in enumerate(rows):
    y = Y0 + 24 + i * RH + (26 if i >= 3 else 0)
    if i == 3:
        s.line(LX, y - 46, W - 20, y - 46, "line", 2)
        s.text(LX, y - 26 - 8, "散布", "b", "start", "mut")
    s.text(LX, y + 7, lab, "t", "start", "ink")
    X = lambda v: AX0 + (v - a0) / (a1 - a0) * (AX1 - AX0)
    s.line(AX0, y, AX1, y, "line2", 1.5)
    s.text(AX0, y + 26, f"{a0:g}", "s", "middle", "ink2")
    s.text(AX1, y + 26, f"{a1:g}", "s", "middle", "ink2")
    s.rect(X(lo) - (3 if hi == lo else 0), y - 8, max(X(hi) - X(lo), 6), 16, "panel3", r=8)
    s.line(X(med), y - 11, X(med), y + 11, "ink2", 2.5)
    s.circle(X(real), y, 9, "mut", "on", 2)
    s.text(X(real) - (26 if real > 5 else 0), y - 16, f"{real:g}", "s", "middle", "mut")
    if ok:
        s.path(f"M{AX1 + 40} {y} l7 8 l14 -17", "c4", 4)
        s.text(AX1 + 66, y + 7, "同範圍", "t", "start", "c4")
    else:
        s.xmark(AX1 + 46, y, 9, "mut", 4)
        s.text(AX1 + 66, y + 7, "較散" if i != 3 else "略低", "t", "start", "mut")

# bottom conclusion -------------------------------------------------------------------------------
yb = H - 46
s.rect(0, yb - 30, W, 76, "panel2", r=12)
s.text(24, yb, "中心位置有真實 BAM 佐證；散布不夠（真實資料更分散）", "b", "start", "ink")
s.text(24, yb + 28, "統計相近不代表演化樹正確：不同的樹可以產生相似的計數", "s", "start", "mut")

TITLE = "HCC1395 真實 BAM：模擬計數的中心對得上，散布不夠"
NOTES = ("這頁要看的是：用 HCC1395 的真實 long read BAM 檢查我們的模擬計數像不像真的。"
         "上面是比較的兩邊：真實端是 HCC1395 ONT 純腫瘤，取 copy number 1 加 1 的 1,094 個 SNV，深度 40×，purity 約 0.99；"
         "模擬端是固定參數，深度也改成 40×，跑 20 棵樹。灰色條是 20 棵模擬樹的最小到最大，黑線是中位數，紅點是真實值。"
         "上面三列是中心位置：VAF 中位數、VAF 第一四分位、在 SNV 那條 HP 上 VAF 至少 0.9 的比例，紅點都落在灰色條裡，同範圍。"
         "下面四列是散布：alt 只在一條 HP 的比例略低；VAF 第三四分位、HP1 深度比例的四分位距、深度的變異數除以平均，真實都比模擬大，"
         "也就是真實資料比模擬分散。最下面：中心位置有真實 BAM 佐證，散布不夠；而且統計相近不代表演化樹正確，因為不同的樹可以產生相似的計數。")

write_page("hcc1395", page("hcc1395", TITLE, s, notes=NOTES))
