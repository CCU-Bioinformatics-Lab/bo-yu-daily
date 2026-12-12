"""Page 11 (seg-result): pre-clustering with the copy-number state option (BRIEF 第 11 頁 seg-result, user 2026-12-12). Pure picture.

Numbers only from lab_report/haploclone_reconstruction/2026-12-12f_feature_eval_cn/ (README 追加段, summary_seg.txt):
same 50 copy-number trees; default pre-clustering vs --precluster-segstate.
one-to-one clusters (給 HP) 27 -> 34 (8:1, p 0.039), 1+1 reference 33;
exact trees 給 HP 14 -> 21 (10:3, p 0.092), ＋讀數配對 24 -> 29 (7:2, p 0.18); 1+1 reference 19, 28.
Style copies gen_cn_result.py (page 10): panels, colours, gain cell, fixed-parameter lines.
"""
import slidekit
from slidekit import S, page, write_page, tag

W, H = 1200, 550
s = S("seg-result", W, H + 72)

OLD, NEW = ("預設", "panel3", "ink2"), ("加入拷貝數狀態", "hp1", "hp1")
RW, RH, RR = 58, 10, 44


def gain_cell(cx, cy):
    """Cell after a gain: HP1, HP1, HP2 (as page 10); SNV star on one HP1 copy."""
    s.circle(cx, cy, RR, "on", "c1", 3.5)
    for i, col in enumerate(["hp1", "hp1", "hp2"]):
        y = cy + (i - 1) * 22
        s.bar(cx - RW / 2, y, RW, col, RH)
        if i == 0:
            s.star(cx - RW / 2 + RW * .4, y, 8, "mut")


# ---------------- left: how pre-clustering converts ----------------
s.rect(0, 0, 360, H, "panel", r=14)
s.text(30, 44, "分群怎麼換算", "b", "start", "ink")
for cy, (lab, _, tc), both in [(180, OLD, False), (420, NEW, True)]:
    s.text(30, cy - 82, lab, "h", "start", tc)
    gain_cell(95, cy)
    y1, y2 = cy - 45, cy + 45
    s.arrow(150, cy - 12, 232, y1, None, "ink2", 3, head=10)
    s.text(250, y1 + 8, "1 份", "h", "start", "ink")
    if both:
        s.arrow(150, cy + 12, 232, y2, None, "ink2", 3, head=10)
        s.text(250, y2 + 8, "2 份", "h", "start", "ink")
    else:
        s.line(150, cy + 12, 232, y2, "line", 3, dash=True)
        s.text(250, y2 + 8, "2 份", "h", "start", "panel3")
s.line(30, 296, 330, 296, "line", 1.5)

# ---------------- bar helpers ----------------
Y0, YT = 420, 110
sc = (Y0 - YT) / 50


def axis(x0, x1):
    for v in range(0, 51, 10):
        yy = Y0 - v * sc
        s.line(x0, yy, x1, yy, "line", 1.5)
        s.text(x0 - 12, yy + 7, str(v), "n", "end", "mute")
    s.line(x0, YT, x0, Y0, "ink2", 2.5)
    s.line(x0, Y0, x1, Y0, "ink2", 2.5)


def pair(gx, a, b, ref, BW=50, BG=60):
    for cx, v, (_, fill, tc) in [(gx - BG / 2, a, OLD), (gx + BG / 2, b, NEW)]:
        s.rect(cx - BW / 2, Y0 - v * sc, BW, v * sc, fill, r=3)
        s.text(cx, Y0 - v * sc + 50, str(v), "h", "middle", "on" if fill == "hp1" else "ink")
    ry = Y0 - ref * sc
    s.line(gx - BG - 8, ry, gx + BG + 8, ry, "mut", 2.5, dash=True)


# ---------------- middle: one-to-one clusters ----------------
s.rect(380, 0, 300, H, "panel", r=14)
s.text(405, 44, "分群一對一（共 50 棵）", "b", "start", "ink")
axis(450, 660)
pair(555, 27, 34, 33, BW=56, BG=70)
s.text(555, Y0 - 33 * sc - 52, "1+1：33", "s", "middle", "mut")
s.text(555, Y0 + 40, "8:1，p 0.039", "s", "middle", "ink2")

# ---------------- right: exact trees ----------------
s.rect(700, 0, 500, H, "panel", r=14)
s.text(725, 44, "整棵樹全對（共 50 棵）", "b", "start", "ink")
axis(770, 1175)
for gx, lab, a, b, ref, p in [(870, "給 HP", 14, 21, 19, "p 0.09"), (1075, "＋讀數配對", 24, 29, 28, "p 0.18")]:
    pair(gx, a, b, ref)
    s.text(gx, Y0 + 34, lab, "h", "middle", "ink")
    s.text(gx, Y0 + 64, p, "s", "middle", "ink2")
s.text(1175, YT - 14, "虛線＝1+1：19、28", "s", "end", "mut")

# legend + tag (under middle and right)
lx = 730
for lab, fill, _ in [OLD, NEW]:
    s.rect(lx, 503, 22, 18, fill, r=3)
    s.text(lx + 30, 519, lab, "s", "start", "ink2")
    lx += 52 + slidekit.lib.width(lab, slidekit.SIZES["s"]) + 24
tw = slidekit.lib.width("模擬結果，50 棵", slidekit.SIZES["s"]) + 24
tag(s, 530 - tw / 2, 500, "模擬結果，50 棵", "real")

s.text(W / 2, H + 32, "固定參數：3 個 clone、1000 個 SNV、purity 1.0、深度 40×、沒有定序錯誤；",
       "s", "middle", "ink2")
s.text(W / 2, H + 60, "主幹拷貝數事件 gain 50%、loss 30%；讀長 20 kb、每 Mb 5 個 SNV",
       "s", "middle", "ink2")

NOTES = ("預設的預先分群對每個突變只假設一種拷貝份數；可是在 gain 的片段，突變發生在 gain 之前會在 2 份上，之後只在 1 份上。"
         "加入拷貝數狀態這個選項，把 1 份和 2 份兩種都加總進去算。"
         "同樣 50 棵拷貝數樹，分群一對一從 27 棵變 34 棵，8 比 1，p 值 0.039，回到 1+1 的 33 棵。"
         "整棵樹全對，給 HP 從 14 到 21，加讀數配對從 24 到 29，也回到 1+1 的 19 和 28，"
         "但 50 棵樹還不顯著。這個選項已經合併進 haploclone，預設關。")

write_page("seg-result", page("seg-result", "拷貝數區域：分群加入拷貝數狀態", s, notes=NOTES))
