"""12-09 deck page 10 (mcpherson-tree): how McPherson 2016 built the HGSOC reference tree (patient 2).

User 2026-12-08: 「McPherson 2016 建參考樹，幫我視覺化流程到報告中。分成clone，前面要加pyclone來確定分群」.
Sketch agreed by the user: BRIEF.md section of page 10.
Facts (research/literature/papers/R01_mcpherson_hgsoc_2016/summary.md):
  - bulk WGS + targeted deep sequencing; PyClone 0.12.7 clusters SNVs (§2 of the four steps).
  - patient 2 single-nucleus samples: omentum x2, right ovary x2; 48 primer targets (Table S17); one nucleus per well,
    no whole-genome amplification; each allele called present/absent (§4).
  - SCG v0.3.0 groups nuclei into clones; clone genotype = which PyClone clusters it carries (Table S8):
    A{5,8,11} B{5,8,9,11} C{1,5,8,11} D{1,8,11} E{1,4,5,8,11} F{1,4,5,8}; D loses 5, F loses 11.
  - tree edges (PhyClone ground truth tree.json): A->B, A->C, C->D, C->E, E->F; stochastic Dollo allows loss.
No clone prevalence (CCF) is in the summary, so nodes carry names only.
Icons (ICONS.md): cells (circles), file, red star (SNV), flow arrows, tree nodes. Pill: 文獻整理.
"""
import math

from slidekit import S, page, write_page, tag, cellc, docfile, lib, SIZES, COLORS

# Group colors (one per PyClone cluster; dark enough for white digits; not SNV red, not HP blue/orange).
GROUPS = [1, 4, 5, 8, 9, 11]
# User 2026-12-08 comment: show groups as a-f (PyClone ids 1,4,5,8,9,11 -> a..f).
LETTER = dict(zip(GROUPS, "abcdef"))
GCOL = {1: "#2E8F6E", 4: "#7448B5", 5: "#B8860B", 8: "#1C8AA8", 9: "#B03A6F", 11: "#7A5233"}
for g, c in GCOL.items():
    COLORS[f"g{g}"] = c
COLORS["tis"] = "#EBCBC6"
COLORS["tisl"] = "#B07068"

CLONES = [("A", {5, 8, 11}), ("B", {5, 8, 9, 11}), ("C", {1, 5, 8, 11}),
          ("D", {1, 8, 11}), ("E", {1, 4, 5, 8, 11}), ("F", {1, 4, 5, 8})]

W, H = 1200, 510
s = S("mcpherson-tree", W, H)


def chip(x, y, w, h, col):
    """Tool block as on page 9: tinted fill, left color bar, no frame."""
    s.rect(x, y, w, h, col, None, r=10, op=0.16)
    s.rect(x, y, 6, h, col, None, r=2)


def gchip(x, y, g, w=34, h=30, gain=True, text=None):
    """A PyClone group: filled chip with white number; loss = white chip, dashed group-color frame."""
    t = text or LETTER[g]
    if gain:
        s.rect(x - w / 2, y - h / 2, w, h, f"g{g}", None, r=7)
        s.text(x, y + 7, t, "b", "middle", "on")
    else:
        s.rect(x - w / 2, y - h / 2, w, h, "on", f"g{g}", r=7, sw=2.5, dash=True)
        s.text(x, y + 7, t, "b", "middle", f"g{g}")


# headings + pill ---------------------------------------------------------------------------------------------------
tw = lib.width("文獻整理", SIZES["s"]) + 24
tag(s, W - 8 - tw, 24, "文獻整理", kind="lit")
s.text(14, 60, "① 兩路資料（病人 2）", "h", "start", "ink")

# ① tissue: 4 frozen pieces -----------------------------------------------------------------------------------------
TX = 78
s.text(TX, 204, "腫瘤組織", "h", "middle", "ink")
s.text(TX, 232, "冷凍 4 塊", "s", "middle", "ink2")
for row, (y, lab) in enumerate([(264, "大網膜 ×2"), (334, "右卵巢 ×2")]):
    for dx in (-32, 32):
        s.raw(f'<path d="M{TX + dx - 26},{y} q6,-17 24,-15 q20,-4 26,9 q5,14 -10,20 q-18,8 -32,-2 q-12,-5 -8,-12 z" '
              f'fill="{COLORS["tis"]}" stroke="{COLORS["tisl"]}" stroke-width="2"/>')
    s.text(TX, y + 40, lab, "s", "middle", "ink2")

# upper path: tissue -> bulk file -> PyClone -> SNV groups ----------------------------------------------------------
UY = 124
s.path(f"M{TX} 180 V{UY + 14} Q{TX} {UY} {TX + 14} {UY} H{182}", "ink2", 2.5)
s.poly([(190, UY), (180, UY - 6), (180, UY + 6)], "ink2")
docfile(s, 194, UY - 38, w=60, h=76)
s.text(224, UY + 66, "bulk 定序", "s", "middle", "ink")
s.text(224, UY + 92, "WGS＋targeted", "s", "middle", "ink2")
s.arrow(260, UY, 296, UY, c="ink2", sw=2.5, head=9)
PX0, PW = 300, 128
chip(PX0, UY - 24, PW, 48, "c5")
s.text(PX0 + PW / 2 + 3, UY + 8, "PyClone", "h", "middle", "ink")
s.text(PX0 + PW / 2, UY + 54, "確定 SNV 分群", "s", "middle", "ink2")

# table geometry (shared by the group header and the SCG arrow)
CX0, CW, CG = 640, 36, 4
ROW0, PITCH, RH = 176, 42, 32
LASTY = ROW0 + 5 * PITCH


def colx(i):
    return CX0 + i * (CW + CG) + CW / 2


s.arrow(PX0 + PW + 4, UY, CX0 - 12, UY, c="ink2", sw=2.5, head=9)
s.star(452, UY - 22, 9, "mut")
s.text(466, UY - 15, "6 個 SNV 群", "s", "start", "ink")
for i, g in enumerate(GROUPS):
    gchip(colx(i), UY, g, w=CW)

# zoom on group a (user comment 2026-12-08): a few SNVs inside group a (PyClone cluster 1 = 21 SNVs, Table S16)
ZX0, ZY0, ZW, ZH = 438, 150, 158, 104
s.line(colx(0), UY + 16, ZX0 + ZW, ZY0 + 10, "g1", 2, dash=True)
s.rect(ZX0, ZY0, ZW, ZH, "on", "g1", r=10, sw=2.5, dash=True)
s.text(ZX0 + ZW / 2, ZY0 + 26, "放大：a 群", "s", "middle", "g1")
for j, nm in enumerate(["SNV1", "SNV2", "SNV3"]):
    zx = ZX0 + 29 + j * 50
    s.star(zx, ZY0 + 52, 9, "mut")
    s.text(zx, ZY0 + 84, nm, "n", "middle", "ink")

# lower path: tissue -> one nucleus per well -> 48 sites present/absent -> SCG -----------------------------------------
LY = 334
s.arrow(TX + 64, LY, 184, LY, c="ink2", sw=2.5, head=9)
WX0, WY0, WS = 188, 286, 30
s.rect(WX0 - 6, WY0 - 6, 4 * WS + 12, 3 * WS + 12, "on", "line2", r=10, sw=2)
for r_ in range(3):
    for c_ in range(4):
        x, y = WX0 + c_ * WS, WY0 + r_ * WS
        s.rect(x + 2, y + 2, WS - 4, WS - 4, "panel", "line", r=4, sw=1)
        cellc(s, x + WS / 2, y + WS / 2, "#C9D2CC", r=8)
s.text(WX0 + 2 * WS, WY0 + 3 * WS + 36, "細胞核分開", "s", "middle", "ink2")
s.text(WX0 + 2 * WS, WY0 + 3 * WS + 72, "一顆一顆定序", "s", "middle", "ink2")
s.text(WX0 + 2 * WS, WY0 - 14, "588 顆細胞核", "s", "middle", "ink")

s.arrow(WX0 + 4 * WS + 10, LY, 336, LY, c="ink2", sw=2.5, head=9)
MX = 352
CALLS = [(1, 0, 1, 1, 0), (1, 1, 0, 1, 0), (0, 1, 1, 0, 1), (1, 0, 0, 1, 1)]
for k, row in enumerate(CALLS):
    y = 300 + k * 24
    cellc(s, MX, y, "#C9D2CC", r=8)
    for j, v in enumerate(row):
        s.circle(MX + 24 + j * 18, y, 6, "mut" if v else "on", "mut", 2)
LGY = 412
s.circle(MX - 2, LGY - 6, 6, "mut", "mut", 2)
s.text(MX + 8, LGY, "有", "s", "start", "ink2")
s.circle(MX + 46, LGY - 6, 6, "on", "mut", 2)
s.text(MX + 56, LGY, "沒有", "s", "start", "ink2")

s.arrow(MX + 24 + 4 * 18 + 12, LY, 500, LY, c="ink2", sw=2.5, head=9)
SCX, SCW = 504, 84
chip(SCX, LY - 24, SCW, 48, "c2")
s.text(SCX + SCW / 2 + 3, LY + 8, "SCG", "h", "middle", "ink")
s.text(SCX + SCW / 2, LY + 54, "分 clone", "s", "middle", "ink2")

# bracket in front of the clone rows
BX = 606
s.arrow(SCX + SCW + 2, LY, BX - 4, LY, c="ink2", sw=2.5, head=9)
s.path(f"M{BX + 8} {ROW0 - RH / 2} H{BX} V{LASTY + RH / 2} H{BX + 8}", "ink2", 2.5)

# ② clone x group table ---------------------------------------------------------------------------------------------
TCX = CX0 + 3 * (CW + CG) - CG / 2
s.text(TCX - 20, 60, "② 每個 clone 含哪些 SNV 群", "h", "middle", "ink")
for k, (L, have) in enumerate(CLONES):
    y = ROW0 + k * PITCH
    s.text(CX0 - 12, y + 8, L, "b", "end", "ink")
    for i, g in enumerate(GROUPS):
        s.rect(colx(i) - CW / 2, y - RH / 2, CW, RH, f"g{g}" if g in have else "on", "line2", r=4, sw=1.5)
s.rect(CX0, LASTY + 44, 22, 18, "g1", None, r=3)
s.text(CX0 + 30, LASTY + 60, "含", "s", "start", "ink2")
s.rect(CX0 + 72, LASTY + 44, 22, 18, "on", "line2", r=3, sw=1.5)
s.text(CX0 + 102, LASTY + 60, "不含", "s", "start", "ink2")

# zoom on clone E (user comment 2026-12-08): two nuclei, each SNV present (red) or absent (white) per group
EY = ROW0 + 4 * PITCH
ERX1 = colx(5) + CW / 2 + 4
s.rect(CX0 - 4, EY - RH / 2 - 4, ERX1 - CX0 + 8, RH + 8, None, "ink2", r=6, sw=2, dash=True)
ZBY0, ZBH = 456, 52
s.line(ERX1 + 6, EY, ERX1 + 6, ZBY0 + ZBH / 2, "ink2", 2, dash=True)
s.line(ERX1 + 6, ZBY0 + ZBH / 2, ERX1, ZBY0 + ZBH / 2, "ink2", 2, dash=True)
s.rect(CX0 - 40, ZBY0, ERX1 - CX0 + 40, ZBH, "on", "ink2", r=8, sw=2, dash=True)
s.text(CX0 - 50, ZBY0 + ZBH / 2 + 7, "放大：clone E", "s", "end", "ink2")
E_HAVE = dict(CLONES)["E"]
for k_ in range(2):
    yy = ZBY0 + 15 + k_ * 22
    cellc(s, CX0 - 20, yy, "#C9D2CC", r=9)
    for i, g in enumerate(GROUPS):
        if g in E_HAVE:
            s.circle(colx(i), yy, 7, "mut", "mut", 2)
        else:
            s.circle(colx(i), yy, 7, "on", "mut", 2)

# ③ tree ------------------------------------------------------------------------------------------------------------
s.text(1000, 60, "③ 比集合排樹", "h", "middle", "ink")
NR = 22
# stochastic Dollo model block (user 2026-12-08): table -> model -> tree
MX0, MY0, MW, MH = 905, 76, 210, 56
chip(MX0, MY0, MW, MH, "c3d")
s.text(MX0 + MW / 2 + 3, MY0 + 24, "stochastic Dollo", "b", "middle", "ink")
s.text(MX0 + MW / 2 + 3, MY0 + 47, "演化樹模型", "s", "middle", "ink2")
s.path(f"M{colx(5) + CW / 2 + 6} {ROW0} H{MX0 - 14} V{MY0 + MH / 2} H{MX0 - 8}", "ink2", 2.5)
s.poly([(MX0, MY0 + MH / 2), (MX0 - 10, MY0 + MH / 2 - 6), (MX0 - 10, MY0 + MH / 2 + 6)], "ink2")
s.arrow(1010, MY0 + MH + 2, 1010, 180 - 22 - 4, c="ink2", sw=2.5, head=9)
NODE = {"A": (1010, 180), "B": (920, 270), "C": (1080, 270), "D": (1010, 360), "E": (1140, 360), "F": (1140, 450)}
EDGES = [("A", "B", 9, True, "L"), ("A", "C", 1, True, "R"), ("C", "D", 5, False, "L"),
         ("C", "E", 4, True, "R"), ("E", "F", 11, False, "L")]
for p, q, g, gain, side in EDGES:
    (x1, y1), (x2, y2) = NODE[p], NODE[q]
    a = math.atan2(y2 - y1, x2 - x1)
    s.line(x1 + NR * math.cos(a), y1 + NR * math.sin(a), x2 - NR * math.cos(a), y2 - NR * math.sin(a),
           "ink2" if gain else "line2", 3, dash=not gain)
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    w = 40
    off = (w / 2 + 12) * (-1 if side == "L" else 1)
    gchip(mx + off, my, g, w=w, gain=gain, text=("+" if gain else "−") + LETTER[g])
for L, (x, y) in NODE.items():
    s.circle(x, y, NR, "on", "ink2", 3)
    s.text(x, y + 8, L, "b", "middle", "ink")

# legend under the tree
LX = 910
gchip(LX + 22, 400, 9, w=40, text="+" + LETTER[9])
s.text(LX + 52, 407, "新突變", "s", "start", "ink2")
gchip(LX + 22, 440, 5, w=40, gain=False, text="−" + LETTER[5])
s.text(LX + 52, 447, "流失", "s", "start", "ink2")
s.text(LX - 14, 494, "模型允許突變流失", "s", "start", "ink2")

TITLE = "McPherson 參考樹：PyClone 分 SNV 群，單核分 clone，再排成樹"
NOTES = ("這頁是 McPherson 2016 病人 2 的建樹流程。"
         "第一步，腫瘤分兩路：bulk 定序用 PyClone 把 SNV 分成六群；588 顆細胞核分開、一顆一顆定序，看每個位點有沒有突變。"
         "第二步，SCG 把細胞分成 A 到 F 六個 clone，上色就是含這群。"
         "第三步，比集合排樹：A 是根，B 多 9，C 多 1，E 再多 4；D 少 5，F 少 11，模型允許流失。"
         "單核只測少數位點，SNV 群又來自 bulk 的 PyClone，所以參考樹不完全獨立於 bulk。"
         "PhyClone 論文就是拿這棵樹當真值。")

write_page("mcpherson-tree", page("mcpherson-tree", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
