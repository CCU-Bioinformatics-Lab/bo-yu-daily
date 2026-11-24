"""Page 23 (hp-tag-compare, user 2026-11-24): HP tags in real vs simulated bulk.

Same data and filter as page 22 (gen_bulk_compare.py): HG008 hg008_strict.tsv (3,381 SNVs, ONT) vs diplosim
seed 5825 (3,999 SNVs); alt >= 3 and VAF >= 0.07.
  - Per SNV: share of its alt reads that carry an HP tag ((alt_hp1 + alt_hp2) / all alt).
  - Totals: tagged alt reads 73,452 / 91,634 (80.2%) vs 111,473 / 111,473 (100%).
  - SNVs whose alt reads carry no HP at all (snv_hp NA): 367 / 3,381 (10.9%) vs 0.
  - alt reads on the other HP (SNV's HP = HP of its tagged alt reads; every SNV has a clear majority, no ties):
    404 of 73,452 tagged alt reads (0.55%), in 345 of 3,014 SNVs; diplosim 0 (it never mis-tags, 11-06 decision).
"""
import csv
from pathlib import Path

from slidekit import S, page, write_page, tag

D = Path(__file__).resolve().parents[2] / "lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim"


def keep(ref, alt):
    return ref + alt and alt >= 3 and alt / (ref + alt) >= 0.07


hg = []
for r in csv.DictReader(open(D / "hg008_strict.tsv"), delimiter="\t"):
    if keep(int(r["ref_counts"]), int(r["alt_counts"])):
        a1, a2, au = int(r["alt_hp1"]), int(r["alt_hp2"]), int(r["alt_unphased"])
        hg.append((a1 + a2) / (a1 + a2 + au))
sim = []
for r in csv.DictReader(open(D / "select/seed5825/diplosim.tsv"), delimiter="\t"):
    ref, alt = int(r["REF_COUNT"]), int(r["VAR_COUNT"])
    if keep(ref, alt):
        sim.append((int(r["HP1_ALT"]) + int(r["HP2_ALT"])) / alt)

W, H = 1200, 520
s = S("hp-tag-compare", W, H)
PW = 588
SER = [("HG008 真實 bulk", "c4", hg), ("diplosim 模擬 bulk", "c2", sim)]

# ---- left: per-SNV share of HP-tagged alt reads, 10 bins ----------------------------------------------------
s.rect(0, 0, PW, H, "panel", r=12)
s.text(24, 38, "每個 SNV 的 alt read 帶 HP 標記的比例", "h", "start", "ink")
lx = 24
for name, col, _ in SER:
    s.rect(lx, 58, 22, 14, col, None, r=3)
    s.text(lx + 30, 71, name, "s", "start", "ink")
    lx += 230
gx0, gx1, gy0, gy1, ymax = 80, PW - 24, 128, 420, 100
s.text(24, gy0 - 14, "SNV 比例", "s", "start", "ink2")
s.line(gx0, gy1, gx1, gy1, "line2", 2)
s.line(gx0, gy0, gx0, gy1, "line2", 2)
for yt in (0, 50, 100):
    y = gy1 - yt / ymax * (gy1 - gy0)
    s.text(gx0 - 10, y + 6, f"{yt}%", "s", "end", "ink2")
NB = 10
bw = (gx1 - gx0) / NB
for k, (name, col, vals) in enumerate(SER):
    cnt = [0] * NB
    for v in vals:
        cnt[min(int(v * NB), NB - 1)] += 1
    for i, c in enumerate(cnt):
        pct = c / len(vals) * 100
        if pct <= 0:
            continue
        h = pct / ymax * (gy1 - gy0)
        x = gx0 + i * bw + 4 + k * (bw - 8) / 2
        s.rect(x, gy1 - h, (bw - 8) / 2 - 2, h, col, None, r=3)
for t in (0, 50, 100):
    x = gx0 + t / 100 * (gx1 - gx0)
    s.text(x, gy1 + 28, f"{t}%", "s", "middle", "ink2")
s.text((gx0 + gx1) / 2, gy1 + 58, "這個 SNV 的 alt read 有幾成帶 HP 標記", "s", "middle", "ink")
s.text(24, 506, "最左一格：alt read 全部沒有 HP 的 SNV", "s", "start", "ink2")

# ---- right: three totals ----------------------------------------------------------------------------------
RX = PW + 24
s.rect(RX, 0, PW, H, "panel", r=12)
s.text(RX + 24, 38, "整體數字", "h", "start", "ink")
tag(s, RX + PW - 120, 32, "實際結果", "real")
C1, C2 = RX + 330, RX + 470
for x, (name, col, _) in zip((C1, C2), SER):
    s.rect(x - 11, 62, 22, 14, col, None, r=3)
    s.text(x, 98, name.split(" ")[0], "s", "middle", "ink")
rows = [("alt read 帶 HP 標記", "80.2%", "73,452／91,634 條", "100%", "全部"),
        ("alt read 全部沒有\nHP 的 SNV", "10.9%", "367／3,381 個", "0%", "0 個"),
        ("alt read 落在另一條 HP", "0.55%", "404／73,452 條", "0%", "0 條")]
for k, (lab, v1, d1, v2, d2) in enumerate(rows):
    y = 160 + k * 110
    s.line(RX + 24, y - 40, RX + PW - 24, y - 40, "line", 1.5)
    parts = lab.split("\n")
    for j, ln in enumerate(parts):
        s.text(RX + 24, y + 8 + (j - (len(parts) - 1) / 2) * 28, ln, "b", "start", "ink")
    s.text(C1, y, v1, "big", "middle", "ink")
    s.text(C1, y + 28, d1, "s", "middle", "ink2")
    s.text(C2, y, v2, "big", "middle", "ink")
    s.text(C2, y + 28, d2, "s", "middle", "ink2")
s.text(RX + 24, 506, "另一條 HP：345 個 SNV 至少有 1 條這種 read", "s", "start", "ink2")

TITLE = "真實 bulk 有兩成 alt read 沒有 HP 標記，模擬全部都有"
NOTES = ("這頁接著上一頁，比 HP 標記。資料和上一頁一樣：綠色 HG008 真實 bulk，紫色 diplosim 模擬 bulk。"
         "左邊是每個 SNV 的 alt read 裡，有幾成帶 HP 標記。模擬的 SNV 全部在最右邊那格，因為 diplosim 的每條 read 都有 HP。"
         "HG008 大部分也在最右邊，但最左邊有一格，代表這些 SNV 的 alt read 全部沒有 HP 標記，看不出 SNV 在哪一條。"
         "右邊是整體數字：HG008 的 alt read 有 80.2% 帶 HP 標記，模擬是 100%；alt read 全部沒有 HP 的 SNV，HG008 有 367 個，10.9%，模擬是 0；"
         "還有一種是 alt read 落在另一條 HP 上，照理說一個 SNV 只在一條 HP，這種 read 應該是定相或比對出錯，HG008 有 404 條，0.55%，分布在 345 個 SNV，模擬是 0。"
         "這些都是觀測層的現象，diplosim 在 11 月 6 日就決定不模擬；這頁量出的是真實資料比模擬多了多少 HP 不確定性。")

write_page("hp-tag-compare", page("hp-tag-compare", TITLE, s, notes=NOTES))
