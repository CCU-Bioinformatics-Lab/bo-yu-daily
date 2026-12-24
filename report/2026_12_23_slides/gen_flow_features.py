"""12-23 deck page flow-features (user 2026-12-19: 「把第二頁的流程圖，改成diplosim加上hp分向和讀數配對模擬，插入到第二頁後面，並且刪除掉baseline的部分」).
Same flow as validation-flow (page before) with one lane only: diplosim -> HP phasing + read pairs -> haploclone (cluster, order the tree) -> compare with
the true tree. The no-feature lane, the bar comparison and the 下一個特徵 loop are gone.
"""
from slidekit import S, page, write_page, lib, icons

W, H = 1200, 520
s = S("flow-features", W, H)
ARW = dict(c="ink2", sw=4, head=14)
YA, YB = 196, 396          # file HP, file read pairs
YM = (YA + YB) / 2
RIM = dict(out=(.8, .6), into=(.8, .5))  # where the tree branches meet the circles


# ---- small pictograms ----------------------------------------------------------------------------------
# ---- 1. diplosim: dice + 50 trees ----
SX, SW, SY, SH = 10, 206, 186, 220
SC = SX + SW / 2
s.rect(SX, SY, SW, SH, "panel", "ink2", r=18, sw=3)
s.text(SC, SY + 42, "diplosim", "h", "middle", "ink")
icons.dice(s, SX + 16, SY + 78, 54)
icons.tree_cards(s, SX + 88, SY + 76)
s.text(SX + 134, SY + 190, "50 棵", "b", "middle", "ink")

# ---- 2. the two simulated features ----
JX = SX + SW + 26
s.line(SX + SW, YM, JX, YM, "ink2", 4)
s.line(JX, YA, JX, YB, "ink2", 4)
FX, FW, FH = JX + 34, 138, 124
for y, lab in ((YA, "HP 分相"), (YB, "讀數配對")):
    s.arrow(JX, y, FX - 6, y, **ARW)
    icons.docfile(s, FX, y - FH / 2, w=FW, h=FH)
    s.text(FX + FW / 2, y + FH / 2 + 32, lab, "h", "middle", "ink")
for i, (dx, w, c) in enumerate([(0, 46, "hp1"), (56, 52, "hp2"), (14, 60, "hp1"), (82, 32, "hp2"), (0, 34, "hp2"), (44, 60, "hp1")]):
    s.bar(FX + 12 + dx, YA - 34 + (i // 2) * 24, w, c, 11)
s.text(FX + 42, YA + 48, "HP1", "s", "middle", "hp1"); s.text(FX + 96, YA + 48, "HP2", "s", "middle", "hp2")
for j, p in enumerate(("11", "10", "01", "00")):
    y = YB - 32 + j * 25
    icons.read_line(s, FX + 16, FX + FW - 16, y, icons.HP11 if "1" in p else "#1F2A37", 4)
    for x, on in ((FX + 46, p[0] == "1"), (FX + 92, p[1] == "1")):
        icons.read_dot(s, x, y, on, 6.5, alt_r=7)

# ---- 3. haploclone: dots -> groups -> tree ----
BX, BW, BY, BH = FX + FW + 92, 420, 148, 300
KX = FX + FW + 40
for y in (YA, YB):
    s.line(FX + FW + 6, y, KX, y, "ink2", 4)
s.line(KX, YA, KX, YB, "ink2", 4)
s.arrow(KX, YM, BX - 6, YM, **ARW)
s.rect(BX, BY, BW, BH, "panel", "ink2", r=18, sw=3)
s.text(BX + BW / 2, BY - 14, "haploclone", "h", "middle", "ink")
DOT_X, GRP_X, TREE_X = BX + 64, BX + 188, BX + 288
s.text(GRP_X, BY + 40, "分群", "b", "middle", "ink2")
s.text(TREE_X + 50, BY + 40, "排樹", "b", "middle", "ink2")
Y = YM - 4
CEN = {"c1": (-26, -28), "c2": (26, -10), "c3": (-6, 34)}
icons.snv_dots(s, DOT_X, Y, CEN, False)
icons.snv_dots(s, GRP_X, Y, CEN, True)
s.arrow(DOT_X + 54, Y, GRP_X - 56, Y, c="ink2", sw=3.5, head=11)
s.arrow(GRP_X + 56, Y, TREE_X - 22, Y, c="ink2", sw=3.5, head=11)
icons.branch(s, TREE_X, Y, 16, 50, 38, **RIM)
# which feature feeds which step, as haploclone works (user comments 2026-12-19: HP under 分群, 「讀數配對放在排樹」)
PY = BY + BH - 34
for px, lab, hexc in ((GRP_X, "HP 分相", "#2C5F9E"), (TREE_X + 50, "讀數配對", icons.HP11)):
    w = lib.width(lab, lib.SIZES["b"]) + 26
    if px + w / 2 > BX + BW - 12:
        px = BX + BW - 12 - w / 2
    s.raw(f'<rect x="{px - w / 2}" y="{PY - 18}" width="{w}" height="36" rx="18" fill="#FFFFFF" stroke="{hexc}" stroke-width="3"/>')
    s.raw(f'<text x="{px}" y="{PY + 7}" text-anchor="middle" class="b" style="fill:{hexc}">{lab}</text>')
    s.arrow(px, PY - 22, px, Y + 70, c="ink2", sw=3.5, head=11)

# ---- 4. compare with the true tree ----
EQX = BX + BW + 34
icons.equal(s, EQX, Y, True)
s.text(EQX, Y - 24, "？", "big", "middle", "ink2")
TBX, TBW = EQX + 28, 160
s.rect(TBX, Y - 74, TBW, 148, "on", "ink2", r=14, sw=2.5, dash=True)
icons.branch(s, TBX + 28, Y, 16, 50, 38, **RIM)
TOPY, TRX = 60, TBX + TBW / 2
s.path(f"M{SC} {SY} L{SC} {TOPY} L{TRX} {TOPY}", c="ink2", sw=4)
s.arrow(TRX, TOPY, TRX, Y - 78, **ARW)
s.text((SC + TRX) / 2, TOPY - 14, "真值", "h", "middle", "ink")

TITLE = "驗證流程：加上 HP 分相和讀數配對"
NOTES = ("這頁接第 2 頁的流程，把 diplosim 換成加了兩個特徵的版本，不再畫沒加特徵的對照。"
         "diplosim 隨機產生 50 棵樹，每棵模擬兩種 long read 資料。"
         "第一種是 HP 分相，每條 read 知道來自 HP1 還是 HP2。"
         "第二種是讀數配對，一條 read 同時蓋到兩個 SNV，就有兩個都帶、只帶一個、都沒帶這幾種組合。"
         "兩種資料交給 haploclone，用在不同步驟：分群用 HP 分相，讓每個 SNV 的比例更準；排樹用讀數配對，看兩個突變有沒有一起出現，判斷是祖先和後代，還是兄弟。"
         "最後拿重建的樹和模擬的真值比，看形狀是不是一樣；問號表示不一定每棵都對。")

write_page("flow-features", page("flow-features", TITLE, s, notes=NOTES))
