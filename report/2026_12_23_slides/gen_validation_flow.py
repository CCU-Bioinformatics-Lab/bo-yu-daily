"""12-23 deck page 4 (validation-flow): the validation loop for one long-read feature, as pictures (user 2026-12-12:
「重新設計第四頁視覺化，太多不好懂文字，改成更圖像化的表達，不要都文字」).

diplosim box (dice = random trees, a stack of tree icons = 50 棵) -> two bulk files (grey reads = 不加, HP1/HP2
coloured reads = 加) -> haploclone box: grey dot scatter -> coloured groups (分群) -> tree (排樹); without the
feature two groups stay lumped (half-coloured node) -> each reconstructed tree beside a copy of the 真值 tree with
a drawn = (match) or a red slashed = (no match) -> two bars over the same 50 trees (不加 short, 加 tall) -> 留下,
or a magnifier over a tree = 找原因 -> loop arrow back to diplosim: 下一個特徵. Fixed parameters live in the notes.
See BRIEF.md 第 4 頁 validation-flow.
"""
from slidekit import S, page, write_page, lib, icons

W, H = 1200, 560
s = S("validation-flow", W, H)
ARW = dict(c="ink2", sw=4, head=14)
YA, YB = 222, 398          # lane 不加, lane 加
YM = (YA + YB) / 2


RIM = dict(out=(.8, .6), into=(.8, .5))  # where the tree branches meet the circles

# ---- 1. diplosim: dice + a stack of trees (50 棵) ------------------------------------------------------
SX, SW, SY, SH = 18, 166, 196, 186
SC = SX + SW / 2
s.rect(SX, SY, SW, SH, "panel", "ink2", r=18, sw=3)
s.text(SC, SY + 36, "diplosim", "b", "middle", "ink")
icons.dice(s, SX + 14, SY + 60)
icons.tree_cards(s, SX + 76, SY + 58, "s")
s.text(SX + 111, SY + 150, "50 棵", "b", "middle", "ink")

# -> two bulk files: same reads, without and with the feature (HP1 blue / HP2 orange)
JX = SX + SW + 18
s.line(SX + SW, SY + SH / 2, JX, SY + SH / 2, "ink2", 4)
s.line(JX, YA, JX, YB, "ink2", 4)
FX, FW, FH = JX + 26, 86, 100
READS = [(0, 30), (38, 32), (8, 40), (52, 18), (0, 24), (30, 40)]
for y, coloured, lab in ((YA, False, "不加"), (YB, True, "加")):
    s.arrow(JX, y, FX - 6, y, **ARW)
    icons.docfile(s, FX, y - FH / 2, w=FW, h=FH)
    for i, (dx, w) in enumerate(READS):
        col = ("hp1" if i in (0, 3, 4) else "hp2") if coloured else "unphased"
        s.bar(FX + 9 + dx, y - 30 + (i // 2) * 20, w, col, 8)
    s.text(FX + FW / 2, y + FH / 2 + 30, lab, "b", "middle", "ink")
    if not coloured:
        s.text(FX + FW / 2, y - FH / 2 - 12, "baseline", "s", "middle", "ink2")
s.text(FX + 22, YB + 37, "HP1", "s", "middle", "hp1")
s.text(FX + 64, YB + 37, "HP2", "s", "middle", "hp2")

# ---- 2. haploclone: dots -> coloured groups (分群) -> tree (排樹) ---------------------------------------
BX, BW, BY, BH = FX + FW + 34, 404, 120, 368
s.rect(BX, BY, BW, BH, "panel", "ink2", r=18, sw=3)
s.text(BX + BW / 2, BY - 14, "haploclone", "b", "middle", "ink")
DOT_X, GRP_X, TREE_X = BX + 56, BX + 172, BX + 268
s.text(GRP_X, BY + 34, "分群", "s", "middle", "ink2")
s.text(TREE_X + 48, BY + 34, "排樹", "s", "middle", "ink2")
LAYOUT = {  # cluster centres: without the feature c2 and c3 overlap; with it, three clear groups
    "A": {"c1": (-20, -22), "c2": (8, 14), "c3": (18, 24)},
    "B": {"c1": (-22, -24), "c2": (22, -8), "c3": (-6, 28)},
}
for lane, y in (("A", YA), ("B", YB)):
    s.arrow(FX + FW + 6, y, BX - 6, y, **ARW)
    cen = LAYOUT[lane]
    icons.snv_dots(s, DOT_X, y, cen, False, "s")
    s.arrow(DOT_X + 46, y, GRP_X - 52, y, c="ink2", sw=3, head=11)
    if lane == "A":  # c1 alone; c2 + c3 lumped into one group
        s.raw(f'<ellipse cx="{GRP_X - 20:.1f}" cy="{y - 24:.1f}" rx="19" ry="19" style="fill:#2EA57F;opacity:.18"/>')
        s.raw(f'<ellipse cx="{GRP_X + 13:.1f}" cy="{y + 19:.1f}" rx="26" ry="23" style="fill:#8456C4;opacity:.12;stroke:#46574F;stroke-width:2;stroke-dasharray:5 4"/>')
    icons.snv_dots(s, GRP_X, y, cen, True, "s", halo=lane == "B")
    s.arrow(GRP_X + 48, y, TREE_X - 20, y, c="ink2", sw=3, head=11)
    if lane == "A":
        icons.chain(s, TREE_X, y, ["normal", "c1", ("c2", "c3")], 14, 48, half_sw=2, half_rim="on")
    else:
        icons.branch(s, TREE_X, y, 14, 48, 30, **RIM)

# ---- 3. each reconstructed tree beside the 真值 tree --------------------------------------------------------
EQX = BX + BW + 30
TX0 = EQX + 50
TBX, TBW = TX0 - 26, 152
for y, ok in ((YA, False), (YB, True)):
    icons.equal(s, EQX, y, ok)
    s.rect(TBX, y - 50, TBW, 100, "on", "ink2", r=14, sw=2.5, dash=True)
    icons.branch(s, TX0, y, 14, 48, 30, **RIM)
# 真值 comes straight from diplosim along the top
TOPY = 46
TRX = TBX + TBW / 2
s.path(f"M{SC} {SY} L{SC} {TOPY} L{TRX} {TOPY}", c="ink2", sw=4)
s.arrow(TRX, TOPY, TRX, YA - 50 - 4, **ARW)
s.line(TRX, YA + 50, TRX, YB - 50, "ink2", 3, dash=True)
s.text((SC + TRX) / 2 + 60, TOPY - 12, "真值", "b", "middle", "ink")

# ---- 4. decision: two bars over the same 50 trees ----------------------------------------------------------
KX = TBX + TBW + 18
s.line(TBX + TBW, YA, KX, YA, "ink2", 3)
s.line(TBX + TBW, YB, KX, YB, "ink2", 3)
s.line(KX, YA, KX, YB, "ink2", 3)
CX0, BASE = KX + 26, YM + 50
s.arrow(KX, YM - 20, CX0 - 4, YM - 20, c="ink2", sw=3, head=11)
BW1 = 34
s.rect(CX0 + 8, BASE - 22, BW1, 22, "unphased", None, r=3)
s.rect(CX0 + 56, BASE - 116, BW1, 116, "hp1", None, r=3)
s.line(CX0, BASE, CX0 + 98, BASE, "ink2", 3)
s.text(CX0 + 8 + BW1 / 2, BASE + 28, "不加", "s", "middle", "ink")
s.text(CX0 + 56 + BW1 / 2, BASE + 28, "加", "s", "middle", "ink")
s.text(CX0 + 49, BASE - 136, "50 棵", "s", "middle", "ink2")
# 留下
KEEPX = CX0 + 112
s.arrow(CX0 + 98, BASE - 80, KEEPX + 10, BASE - 80, c="c4", sw=3.5, head=12)
kw = lib.width("留下", lib.SIZES["b"]) + 24
s.rect(KEEPX + 12, BASE - 97, kw, 34, "on", "c4", r=17, sw=2.5)
s.text(KEEPX + 12 + kw / 2, BASE - 73, "留下", "b", "middle", "c4")
# no improvement -> magnifier over a tree = 找原因
MX, MY = CX0 + 50, YB + 74
s.arrow(CX0 + 26, BASE + 40, MX - 12, MY - 36, c="ink2", sw=3, head=11, dash=True)
icons.magnifier(s, MX, MY, 28)
s.text(MX + 52, MY + 34, "找原因", "s", "start", "mut")

# ---- 5. loop back to diplosim: 下一個特徵 ----------------------------------------------------------------
RX, LY = W - 10, 534
s.path(f"M{KEEPX + 12 + kw} {BASE - 80} L{RX} {BASE - 80} L{RX} {LY} L{SC} {LY}", c="c4", sw=4)
s.line(MX + 112, MY + 26, RX, MY + 26, "c4", 4)
s.arrow(SC, LY, SC, SY + SH + 4, c="c4", sw=4, head=14)
lw = lib.width("下一個特徵", lib.SIZES["b"]) + 26
s.rect(600 - lw / 2, LY - 18, lw, 36, "paper", "c4", r=18, sw=2.5)
s.text(600, LY + 7, "下一個特徵", "b", "middle", "c4")

TITLE = "模擬和重建的驗證流程"
NOTES = ("這頁是驗證每個特徵的循環。"
         "diplosim 用骰子隨機產生 50 棵樹，直線 25、分支 25；固定 3 個 clone、1000 個 SNV、purity 1.0、40×。"
         "真值樹從上面送到右邊。"
         "同一棵樹產生兩份 bulk：read 不加特徵，和加特徵，例如 HP。"
         "haploclone 先把 SNV 分群再排樹；不加特徵時兩群常被併成一群。"
         "重建的樹跟真值比，整棵樹全對才算。"
         "同 50 棵配對比較，加特徵全對明顯較多、p 小於 0.05 就留下；"
         "沒有就用放大鏡看分不好的樹找原因。然後換下一個特徵。")

write_page("validation-flow", page("validation-flow", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
