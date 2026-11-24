"""Page 22 (bulk-compare, user 2026-11-24): HG008 1+1 real bulk vs diplosim bulk -- VAF and per-site depth.

Data (no new run), lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/:
  HG008: hg008_strict.tsv (ONT bulk, 8 lines all 1+1, on the reference-tree trunk; 3,381 SNVs).
  diplosim: select/seed5825/diplosim.tsv (the tree shown on page 20; 4,000 SNVs, coverage 56, purity 1).
  Same filter as 11-23 (run_compare.py): alt >= 3 and VAF >= 0.07 -> 3,381 and 3,999 SNVs.
Shown as share of SNVs per bin (the two sets differ in size). Colours validated with the dataviz validator
(#2F8F6A vs #8456C4: CVD dE 17.1, normal 25.6, contrast >= 3:1).
"""
import csv
import statistics as st
from pathlib import Path

from slidekit import S, page, write_page, tag

D = Path(__file__).resolve().parents[2] / "lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim"


def load(path, rk, ak):
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        ref, alt = int(r[rk]), int(r[ak])
        d = ref + alt
        if d and alt >= 3 and alt / d >= 0.07:
            out.append((alt / d, d))
    return out


H_ = load(D / "hg008_strict.tsv", "ref_counts", "alt_counts")
S_ = load(D / "select/seed5825/diplosim.tsv", "REF_COUNT", "VAR_COUNT")
SER = [("HG008 真實 bulk", "c4", H_), ("diplosim 模擬 bulk", "c2", S_)]

W, H = 1200, 520
s = S("bulk-compare", W, H)
PW = 588


def hist(vals, lo, hi, w):
    n = int(round((hi - lo) / w))
    c = [0] * n
    for v in vals:
        k = int((v - lo) / w)
        if 0 <= k < n:
            c[k] += 1
    return [x / len(vals) * 100 for x in c]


def panel(x0, title, key, lo, hi, w, ymax, xticks, xlabel, marks):
    s.rect(x0, 0, PW, H, "panel", r=12)
    s.text(x0 + 24, 38, title, "h", "start", "ink")
    tag(s, x0 + PW - 120, 32, "實際結果", "real")
    # legend
    lx = x0 + 24
    for name, col, _ in SER:
        s.line(lx, 66, lx + 28, 66, col, 4)
        s.text(lx + 36, 73, name, "s", "start", "ink")
        lx += 230
    gx0, gx1, gy0, gy1 = x0 + 70, x0 + PW - 24, 128, 420
    s.line(gx0, gy1, gx1, gy1, "line2", 2)
    s.line(gx0, gy0, gx0, gy1, "line2", 2)
    for t in xticks:
        x = gx0 + (t - lo) / (hi - lo) * (gx1 - gx0)
        s.line(x, gy1, x, gy1 + 6, "line2", 2)
        s.text(x, gy1 + 28, f"{t:g}", "s", "middle", "ink2")
    for yt in (0, ymax / 2, ymax):
        y = gy1 - yt / ymax * (gy1 - gy0)
        s.text(gx0 - 10, y + 6, f"{yt:g}%", "s", "end", "ink2")
    s.text((gx0 + gx1) / 2, gy1 + 58, xlabel, "s", "middle", "ink")
    s.text(x0 + 24, gy0 - 14, "SNV 比例", "s", "start", "ink2")
    for name, col, data in SER:
        h = hist([d[key] for d in data], lo, hi, w)
        bw = (gx1 - gx0) / len(h)
        pts = [f"M{gx0:.1f} {gy1:.1f}"]
        for i, v in enumerate(h):
            y = gy1 - min(v, ymax) / ymax * (gy1 - gy0)
            pts.append(f"L{gx0 + i * bw:.1f} {y:.1f} L{gx0 + (i + 1) * bw:.1f} {y:.1f}")
        pts.append(f"L{gx1:.1f} {gy1:.1f}")
        s.path(" ".join(pts), col, 2.5)
    s.text(x0 + 24, 506, marks, "s", "start", "ink")


vh, vs = st.median(v for v, _ in H_), st.median(v for v, _ in S_)
dh = [d for _, d in H_]
ds = [d for _, d in S_]
vmr_h, vmr_s = st.pvariance(dh) / st.mean(dh), st.pvariance(ds) / st.mean(ds)
panel(0, "VAF 分布", 0, 0.0, 1.02, 0.03, 16, [0, 0.25, 0.5, 0.75, 1], "VAF（alt read ÷ 全部 read）",
      f"中位數：HG008 {vh:.3f}、模擬 {vs:.3f}")
panel(PW + 24, "每個位點的深度", 1, 20, 106, 2, 12, [20, 40, 60, 80, 100], "深度（每個位點的 read 數）",
      f"變異數 ÷ 平均：HG008 {vmr_h:.2f}、模擬 {vmr_s:.2f}")

TITLE = "真實 bulk 的 VAF 峰偏左、較寬；深度比模擬分散"
NOTES = ("這頁把 HG008 真實的 bulk 資料和 diplosim 模擬的 bulk 資料放在一起看。"
         "綠線是 HG008，用的是第 20 頁左邊那組 8 株都是 copy number 1 加 1 的 3,381 個 SNV，ONT 定序；紫線是第 20 頁右邊那棵模擬樹的計數，3,999 個 SNV。兩邊 SNV 數不同，所以縱軸用比例。"
         f"左邊是 VAF：兩邊的峰都在 0.5 附近，因為大部分是 main clone 的突變、一條染色體帶；但 HG008 的峰偏左一點，中位數 {vh:.3f} 對 {vs:.3f}，而且比較寬。"
         f"右邊是每個位點的深度：平均都是 56 左右，但 HG008 比較分散，變異數除以平均是 {vmr_h:.2f}，模擬是 {vmr_s:.2f}。"
         "模擬的深度每個位點用同一個平均值隨機產生，所以分散程度是 1；真實資料會受比對、GC 等影響，有的位點特別高或特別低。"
         "這兩個差異都在觀測層，例如 reference bias 和深度不均，diplosim 本來就決定不模擬這些；所以這頁說的是模擬資料比真實乾淨，不是演化樹錯。")

write_page("bulk-compare", page("bulk-compare", TITLE, s, notes=NOTES))
