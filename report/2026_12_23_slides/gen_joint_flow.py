"""12-23 deck page joint-flow (user 2026-12-20: 「在第八頁後面插入，第四頁的架構圖畫成分群排樹都畫最新的聯合分群和聯合排樹，以圖為主，文字不要」).
Copy of flow-features; only the haploclone box changes: both features (small icons = the two files on the left) feed both steps.
Joint clustering = HP + read-pair joint model (experimental program). Joint ordering = haploclone tree step with own-HP counts + read pairs, pair weight 1
(lab_report 2026-12-19_joint_same_reads/tree_arms.sh, arm joint_hp1).
"""
from slidekit import S, page, write_page, lib, icons

W, H = 1200, 520
s = S("joint-flow", W, H)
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
s.text(GRP_X, BY + 40, "聯合分群", "b", "middle", "ink2")
s.text(TREE_X + 50, BY + 40, "聯合排樹", "b", "middle", "ink2")
Y = YM - 4
CEN = {"c1": (-26, -28), "c2": (26, -10), "c3": (-6, 34)}
icons.snv_dots(s, DOT_X, Y, CEN, False)
icons.snv_dots(s, GRP_X, Y, CEN, True)
s.arrow(DOT_X + 54, Y, GRP_X - 56, Y, c="ink2", sw=3.5, head=11)
s.arrow(GRP_X + 56, Y, TREE_X - 22, Y, c="ink2", sw=3.5, head=11)
icons.branch(s, TREE_X, Y, 16, 50, 38, **RIM)
# both features feed both steps, drawn as small icons of the two files (no words)
CY, CW, CH = BY + BH - 42, 60, 48
for px in (GRP_X, TREE_X + 50):
    xl, xr = px - CW / 2 - 5, px + CW / 2 + 5
    for cx, hexc in ((xl, "#2C5F9E"), (xr, icons.HP11)):
        s.raw(f'<rect x="{cx - CW / 2}" y="{CY - CH / 2}" width="{CW}" height="{CH}" rx="10" fill="#FFFFFF" stroke="{hexc}" stroke-width="3"/>')
    for dx, dy, w, c in ((-22, -15, 20, "hp1"), (2, -15, 20, "hp2"), (-22, -4, 14, "hp2"), (-4, -4, 26, "hp1"), (-18, 7, 26, "hp1"), (12, 7, 10, "hp2")):
        s.bar(xl + dx, CY + dy, w, c, 7)
    for dy, p in ((-9, "11"), (9, "10")):
        icons.read(s, xr - 22, xr + 22, CY + dy, [(xr - 10, p[0] == "1"), (xr + 10, p[1] == "1")], sw=3.5, r=5, dot_sw=2.2, alt_r=5.5)
    s.arrow(px, CY - CH / 2 - 5, px, Y + 64, c="ink2", sw=3.5, head=11)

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

TITLE = "驗證流程：聯合分群＋聯合排樹"
NOTES = ("這頁和第 6 頁是同一個流程，只換 haploclone 裡面的兩步。"
         "第 6 頁是上星期的做法：HP 分相只用在分群，讀數配對只用在排樹。"
         "這頁兩步都同時用兩種資料：藍框小圖是 HP 分相，綠框小圖是讀數配對。"
         "聯合分群：SNV 在自己那條 HP 上的比例，加上同一條 read 上兩個突變有沒有一起出現，一起決定有幾群。"
         "聯合排樹：各群的比例改用自己那條 HP 的讀數算，不再用不分 HP 的總讀數；讀數配對的權重從 100 降到 1，才不會蓋過比例的資訊。"
         "聯合分群目前還是實驗程式，還沒放進 haploclone；聯合排樹用的是 haploclone 現有的設定。"
         "結果在下一頁。")

write_page("joint-flow", page("joint-flow", TITLE, s, notes=NOTES))
