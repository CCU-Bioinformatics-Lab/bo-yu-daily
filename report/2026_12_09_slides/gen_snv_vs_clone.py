"""12-09 deck page 11 (snv-vs-clone): SNV groups split mutations (columns), clones split cells (rows).

User 2026-12-08: 「製作能一眼看出來clone群和snv分群的示意圖到報告中，因為我覺得兩個都是一樣的」.
Sketch agreed by the user: BRIEF.md section of page 11.
Facts (McPherson 2016 patient 2, Table S8; same as gen_mcpherson_tree.py): clone A carries groups c,d,f
(PyClone 5,8,11); B = A + e (9); C = A + a (1). Here each group shows 2 SNVs and each clone 2 cells (示意).
Icons (ICONS.md): cell = circle; carries / not carries an SNV = filled / hollow red dot; group chip as page 10.
"""
from slidekit import S, page, write_page, tag, cellc, lib, SIZES, COLORS

# Same group colors and letters as page 10 (PyClone ids 1,4,5,8,9,11 -> a..f).
GCOL = {1: "#2E8F6E", 4: "#7448B5", 5: "#B8860B", 8: "#1C8AA8", 9: "#B03A6F", 11: "#7A5233"}
LETTER = dict(zip([1, 4, 5, 8, 9, 11], "abcdef"))
for g, c in GCOL.items():
    COLORS[f"g{g}"] = c

COLS = [5, 8, 11, 9, 1]                       # c d f e a
CLONES = [("A", {5, 8, 11}), ("B", {5, 8, 11, 9}), ("C", {5, 8, 11, 1})]

W, H = 1200, 452
s = S("snv-vs-clone", W, H)

# grid geometry
GX0, CW, CIN, CGAP = 300, 50, 6, 22           # column width, gap inside a group, gap between groups
GW = 2 * CW + CIN
RY0, RH, RIN, RGAP = 140, 36, 6, 16           # row height, gap inside a clone, gap between clones


def colx(k):
    """Center x of SNV column k (0..9)."""
    g, j = divmod(k, 2)
    return GX0 + g * (GW + CGAP) + j * (CW + CIN) + CW / 2


def rowy(r):
    """Center y of cell row r (0..5)."""
    c, j = divmod(r, 2)
    return RY0 + c * (2 * RH + RIN + RGAP) + j * (RH + RIN) + RH / 2


GX1 = colx(9) + CW / 2
GTOP = rowy(0) - RH / 2
GBOT = rowy(5) + RH / 2

# pill
tw = lib.width("示意", SIZES["s"]) + 24
tag(s, W - 8 - tw, 24, "示意", kind="demo")

# column side: PyClone groups mutations (vertical) ------------------------------------------------------------------
s.text((GX0 + GX1) / 2, 30, "PyClone：看 bulk 頻率，把「突變」分組（直的）", "h", "middle", "ink")
for g in range(5):
    x0 = GX0 + g * (GW + CGAP)
    gid = COLS[g]
    s.path(f"M{x0 + 2} 56 V46 H{x0 + GW - 2} V56", f"g{gid}", 3)
    s.rect(x0 + GW / 2 - 20, 64, 40, 32, f"g{gid}", None, r=7)
    s.text(x0 + GW / 2, 88, LETTER[gid], "b", "middle", "on")
s.text(GX0 - 12, 88, "SNV 群", "s", "end", "ink2")
for k in range(10):
    s.text(colx(k), 124, str(k + 1), "n", "middle", "ink2")
s.text(GX0 - 12, 124, "SNV", "s", "end", "ink2")

# row side: SCG groups cells (horizontal) ---------------------------------------------------------------------------
for ci, (L, have) in enumerate(CLONES):
    ytop = rowy(2 * ci) - RH / 2 - 6
    yb = rowy(2 * ci + 1) + RH / 2 + 6
    s.rect(196, ytop, GX1 - 196 + 10, yb - ytop, "panel", None, r=10)
    s.text(214, (ytop + yb) / 2 + 9, L, "big", "middle", "ink")
    for j in range(2):
        cellc(s, 262, rowy(2 * ci + j), "#C9D2CC", r=15)
s.text(214, GTOP - 12, "clone", "s", "middle", "ink2")
s.lines(10, 222, ["SCG：", "看單細胞，", "把「細胞」", "分組", "（橫的）"], "h", "start", gap=32, color="ink")
s.arrow(150, 284, 188, 284, c="ink2", sw=2.5, head=9)

# grid --------------------------------------------------------------------------------------------------------------
for ci, (L, have) in enumerate(CLONES):
    for j in range(2):
        y = rowy(2 * ci + j)
        for k in range(10):
            gid = COLS[k // 2]
            x = colx(k)
            on = gid in have
            s.rect(x - CW / 2, y - RH / 2, CW, RH, "on", "line2", r=5, sw=1.2)
            if on:
                s.rect(x - CW / 2, y - RH / 2, CW, RH, f"g{gid}", None, r=5, op=0.22)
                s.circle(x, y, 9, "mut", "mut", 2)
            else:
                s.circle(x, y, 9, "on", "mut", 2)

# legend
LY = GBOT + 36
s.circle(GX0 + 10, LY - 7, 9, "mut", "mut", 2)
s.text(GX0 + 28, LY, "細胞帶這個 SNV", "s", "start", "ink2")
s.circle(GX0 + 238, LY - 7, 9, "on", "mut", 2)
s.text(GX0 + 256, LY, "沒帶", "s", "start", "ink2")
cellc(s, GX0 + 352, LY - 7, "#C9D2CC", r=12)
s.text(GX0 + 372, LY, "一顆細胞", "s", "start", "ink2")

# right summary -----------------------------------------------------------------------------------------------------
RX = 960
s.rect(RX - 18, 112, W - RX + 10, 300, "on", "line2", r=14, sw=2)
s.text(RX, 150, "5 個 SNV 群", "big", "start", "ink")
s.text(RX, 190, "≠ 3 個 clone", "big", "start", "ink")
s.line(RX, 212, W - 26, 212, "line", 1.5)
s.text(RX, 246, "clone A 一個", "h", "start", "ink")
s.text(RX, 278, "就含三群：", "h", "start", "ink")
for i, gid in enumerate([5, 8, 11]):
    x = RX + 20 + i * 48
    s.rect(x - 18, 292, 36, 30, f"g{gid}", None, r=7)
    s.text(x, 314, LETTER[gid], "b", "middle", "on")
s.line(RX, 340, W - 26, 340, "line", 1.5)
s.text(RX, 370, "B＝A＋e", "h", "start", "ink")
s.text(RX, 400, "C＝A＋a", "h", "start", "ink")

TITLE = "SNV 群分的是突變，clone 分的是細胞"
CAPTION = "取自 McPherson 病人 2 的 clone A、B、C；每群只畫 2 個 SNV，每個 clone 只畫 2 顆細胞"
NOTES = ("這張表把前一頁的兩件事放在一起。"
         "直的看，每一欄是一個突變，PyClone 看 bulk 裡的頻率，把頻率相近的突變分成一群，這裡有五群。"
         "橫的看，每一列是一顆細胞，SCG 把突變樣式相同的細胞分成一個 clone，這裡是 A、B、C 三個。"
         "所以同一張表有兩個方向：SNV 群分的是突變，clone 分的是細胞。"
         "clone A 一個就帶了 c、d、f 三群，所以群數和 clone 數不一定一樣。"
         "B 比 A 多了 e，C 比 A 多了 a，所以 B 和 C 是從 A 分出去的兩個分支。")

write_page("snv-vs-clone", page("snv-vs-clone", TITLE, s, caption=CAPTION, notes=NOTES))
print("notes chars:", len(NOTES))
