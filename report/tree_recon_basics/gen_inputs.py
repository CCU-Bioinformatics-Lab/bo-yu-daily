"""Page 1 (inputs): what a tree-reconstruction tool reads for each SNV.

One worked example runs through all four panels (E-1, E-5): purity 0.8, SNV1 on HP1, copy number 2,
15 reads -> ref 9, alt 6 -> VAF 0.4. Expected VAF = 0.8*1 / (0.8*2 + 0.2*2) = 0.4, so the numbers agree.
All values are hypothetical (示意).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 590
s = S("inputs", W, H)

PW, GAP, TOP, PH = 276, 32, 0, 380
XS = [i * (PW + GAP) for i in range(4)]


def panel(i, title):
    x = XS[i]
    s.rect(x, TOP, PW, PH, "panel", r=12)
    s.circle(x + 26, TOP + 28, 15, "ink")
    s.text(x + 26, TOP + 35, str(i + 1), "b", "middle", "on")
    s.text(x + 50, TOP + 36, title, "h")
    if i < 3:
        s.arrow(x + PW + 4, TOP + PH / 2, x + PW + GAP - 4, TOP + PH / 2, c="ink2", sw=3)
    return x


# 1. tumor sample -> purity ---------------------------------------------------------
x = panel(0, "腫瘤樣本")
s.rect(x + 22, 62, PW - 44, 130, "on", "line2", r=40, sw=2)
normal = {3, 6}
for k in range(10):
    cx = x + 58 + (k % 5) * 40
    cy = 102 + (k // 5) * 52
    if k in normal:
        s.cell(cx, cy, 17, "normal")
    else:
        s.cell(cx, cy, 17, "c1", stars=("mut",))
s.cell(x + 40, 222, 12, "c1", stars=("mut",))
s.text(x + 60, 229, "腫瘤細胞 8 顆", "s")
s.cell(x + 40, 256, 12, "normal")
s.text(x + 60, 263, "正常細胞 2 顆", "s")
s.text(x + PW / 2, 318, "purity 0.8", "big", "middle", "ink")
s.text(x + PW / 2, 350, "腫瘤細胞 8／10 顆", "s", "middle")

# 2. SNV + copy number --------------------------------------------------------------
x = panel(1, "SNV、copy number")
lx = x + 204
s.line(lx, 70, lx, 262, "mut", 2, dash=True)
s.text(lx, 68, "SNV1", "b", "middle", "mut")
rows = [("腫瘤細胞", "c1", True, 98), ("正常細胞", "normal", False, 196)]
for name, fill, mut, y0 in rows:
    s.cell(x + 42, y0 + 12, 15, fill, stars=("mut",) if mut else ())
    s.text(x + 42, y0 + 52, name, "s", "middle")
    for j, (lab, col) in enumerate([("HP1", "hp1"), ("HP2", "hp2")]):
        yy = y0 + j * 34
        s.text(x + 110, yy + 7, lab, "s", "middle", col)
        s.bar(x + 136, yy, 124, col, h=16)
    if mut:
        s.star(lx, y0, 11)
s.text(x + PW / 2, 318, "copy number 2", "big", "middle", "ink")
s.text(x + PW / 2, 350, "這段 DNA 有 2 份", "s", "middle")

# 3. reads at SNV1 --------------------------------------------------------------------
x = panel(2, "定序 read")
lx = x + 150
s.line(lx, 62, lx, 286, "mut", 2, dash=True)
s.text(lx, 60, "SNV1", "b", "middle", "mut")
starts = [-110, -60, -95, -30, -120, -75, -50, -105, -20, -85, -65, -115, -40, -90, -55]
lens = [180, 150, 200, 110, 210, 170, 140, 190, 120, 175, 160, 220, 130, 185, 150]
alt = {1, 4, 6, 9, 11, 14}
for k in range(15):
    y = 80 + k * 14
    x0 = max(x + 14, lx + starts[k])
    x1 = min(x + PW - 14, lx + starts[k] + lens[k])
    s.rect(x0, y - 3.5, x1 - x0, 7, "panel3", r=3.5)
    if k in alt:
        s.circle(lx, y, 6, "mut")
    else:
        s.circle(lx, y, 6, "on", "ink2", 1.8)
s.circle(x + 40, 312, 7, "mut")
s.text(x + 54, 319, "alt", "s")
s.circle(x + 120, 312, 7, "on", "ink2", 1.8)
s.text(x + 134, 319, "ref", "s")
s.text(x + PW / 2, 352, "depth 15 條 read", "t", "middle", "ink")

# 4. counts -> VAF ----------------------------------------------------------------------
x = panel(3, "計數 → VAF")
bx, sq = x + 26, 13.5
for k in range(15):
    cx = bx + k * (sq + 2.6) + sq / 2
    if k < 9:
        s.circle(cx, 120, sq / 2, "on", "ink2", 1.8)
    else:
        s.circle(cx, 120, sq / 2, "mut")
end_ref = bx + 9 * (sq + 2.6) - 2.6
end_alt = bx + 15 * (sq + 2.6) - 2.6
s.path(f"M{bx} 140 v8 H{end_ref} v-8", "ink2", 2)
s.text((bx + end_ref) / 2, 172, "ref 9 條", "s", "middle")
s.path(f"M{end_ref + 5} 140 v8 H{end_alt} v-8", "mut", 2)
s.text((end_ref + 5 + end_alt) / 2, 172, "alt 6 條", "s", "middle", "mut")
s.path(f"M{bx} 100 v-8 H{end_alt} v8", "ink", 2)
s.text((bx + end_alt) / 2, 82, "depth 15", "s", "middle", "ink")
# VAF as a fraction: alt on top, depth below
fx = x + PW / 2
s.text(x + 40, 236, "VAF", "big", "start", "ink")
s.text(fx + 34, 214, "alt 6", "t", "middle", "mut")
s.line(fx - 8, 224, fx + 76, 224, "ink", 2.5)
s.text(fx + 34, 252, "depth 15", "t", "middle", "ink")
s.text(x + 108, 236, "＝", "big", "middle", "ink")
s.text(x + PW / 2, 318, "VAF 0.4", "big", "middle", "ink")
s.text(x + PW / 2, 350, "帶 SNV 的 read 比例", "s", "middle")

# bottom: the input table the tool reads -------------------------------------------------
y0 = 404
s.rect(0, y0, W, H - y0, "panel2", r=12)
s.text(24, y0 + 36, "重建軟體的輸入", "h")
# document icon
s.rect(40, y0 + 66, 70, 88, "on", "cellline", r=6, sw=2)
for i in range(4):
    s.line(52, y0 + 88 + i * 16, 98, y0 + 88 + i * 16, "line2", 2.5)
s.arrow(120, y0 + 110, 154, y0 + 110, c="ink2", sw=3)
cols = [("SNV", 70, None), ("ref", 90, 4), ("alt", 90, 4), ("copy number", 160, 2)]
tx, ty, rh = 164, y0 + 50, 30
cx = tx
for k, (lab, w, badge) in enumerate(cols):
    s.rect(cx, ty, w, rh, "panel3", r=0)
    s.text(cx + w / 2, ty + 22, lab, "s", "middle", "ink")
    for r_, row in enumerate([("SNV1", "9", "6", "2"), ("SNV2", "12", "3", "2"), ("…", "…", "…", "…")]):
        s.rect(cx, ty + rh * (r_ + 1), w, rh, "on", "line", r=0, sw=1)
        s.text(cx + w / 2, ty + rh * (r_ + 1) + 22, row[k], "s", "middle", "mut" if (k == 2 and r_ < 2) else None)
    cx += w
s.text(cx + 14, ty + 52, "每個 SNV 一列", "s")
# purity: one value per sample
px = 780
s.rect(px, y0 + 62, 300, 90, "on", "cellline", r=10, sw=2)
s.text(px + 150, y0 + 102, "purity 0.8", "big", "middle", "ink")
s.text(px + 150, y0 + 134, "整個樣本只有 1 個值", "s", "middle")
s.text(px - 26, y0 + 114, "＋", "big", "middle", "ink")
tag(s, 1110, y0 + 36, "示意", "demo")

TITLE = "重建腫瘤演化樹的必備材料"
NOTES = ("這頁要看的是重建演化樹時，軟體拿到哪些資料。舉個例子。第一格是腫瘤樣本，10 顆細胞裡 8 顆是腫瘤、2 顆是正常，"
         "所以 purity 是 0.8。第二格放大 SNV1 這個位置：腫瘤細胞的 HP1 上有一個 SNV，這段 DNA 在 HP1、HP2 各一份，"
         "所以 copy number 是 2；正常細胞也是 2 份，但沒有 SNV。第三格是定序後蓋過 SNV1 的 read，一共 15 條，這就是 depth；"
         "紅點是帶 SNV 的 alt，白點是 ref。第四格把 read 數一數：ref 9 條、alt 6 條，alt 除以 depth 得到 VAF 0.4。"
         "最下面是軟體真正讀進去的表：每個 SNV 一列，寫 ref、alt 和 copy number，再加上整個樣本一個 purity。")

write_page("inputs", page("inputs", TITLE, s, notes=NOTES))
