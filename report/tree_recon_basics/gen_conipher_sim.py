"""Page 8 (conipher-sim): how the CONIPHER simulator (TRACERx_simulation_tool, commit facd2d7) makes the
truth answer and the bulk data. Steps follow diplosim/docs/conipher_steps.md S2-S9 (code lines checked 2026-11-21):
  1 random tree: random binary split, prune leaves          topology.py:9-61
  2 SNVs on edges: truncal share on trunk, rest cut randomly evolution.py:35-61
  3 copy number events per position, random order; SNV on A evolution.py:91-181
  4 mix cells: purity ~ U, clone shares ~ Dirichlet(1)       sequencing.py:35-63
  5 expected VAF = mutated copies / all copies               sequencing.py:66-92
  6 depth ~ Poisson, alt ~ Binomial                          sequencing.py:95-104
Outputs: truth (tree edges, clone props, events) and the tree-building input (_TX.tsv)  simulate.py:89-95
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 640
s = S("conipher-sim", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}
CW, CH, GX, GY = 262, 256, 26, 28
X0, Y0 = 0, 44


def dice(x, y, r=12):
    s.rect(x - r, y - r, 2 * r, 2 * r, "on", "ink2", r=4, sw=2)
    for dx, dy in [(-.45, -.45), (.45, .45), (0, 0), (-.45, .45), (.45, -.45)]:
        s.circle(x + dx * r, y + dy * r, 2.4, "ink2")


def card(i, title, line1, line2, ex, rnd=True):
    x = X0 + (i % 3) * (CW + GX)
    y = Y0 + (i // 3) * (CH + GY)
    s.rect(x, y, CW, CH, "panel", r=12)
    s.circle(x + 24, y + 28, 14, "ink")
    s.text(x + 24, y + 35, str(i + 1), "b", "middle", "on")
    s.text(x + 46, y + 35, title, "b", "start", "ink")
    if rnd:
        dice(x + CW - 20, y + 28)
    s.rect(x + 16, y + CH - 92, CW - 32, 32, "hl", r=8)
    s.text(x + CW / 2, y + CH - 69, f"例：{ex}", "s", "middle", "ink")
    s.text(x + CW / 2, y + CH - 42, line1, "s", "middle", "ink")
    s.text(x + CW / 2, y + CH - 16, line2, "s", "middle")
    return x, y


def tree(x, y, stars=False):
    """root (normal) -> trunk clone 1 -> clones 2, 3."""
    r0, n1, n2, n3 = (x, y), (x, y + 34), (x - 40, y + 80), (x + 40, y + 80)
    for a, b in [(r0, n1), (n1, n2), (n1, n3)]:
        s.line(*a, *b, "line2", 3)
    s.circle(*r0, 11, "normal", "cellline", 1.5)
    for p, c in [(n1, 1), (n2, 2), (n3, 3)]:
        s.circle(*p, 13, COL[c], "cellline", 1.5)
    if stars:
        for a, b, k in [(r0, n1, 3), (n1, n2, 2), (n1, n3, 1)]:
            mx, my = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
            for j in range(k):
                s.star(mx + 14 + j * 13, my, 6)


# 1 tree
x, y = card(0, "隨機產生樹", "隨機二分，再剪掉多餘的葉", "", "3 個 clone")
tree(x + CW / 2, y + 56)
# 2 SNVs on edges
x, y = card(1, "SNV 放上樹枝", "主幹放固定比例", "其餘隨機切段給各枝", "1,000 個 SNV，主幹 50%")
tree(x + CW / 2 - 20, y + 56, stars=True)
# 3 copy number
x, y = card(2, "copy number 變化", "每個位點各自隨機 gain／loss", "SNV 都放在 A 這份", "A 多 1 份（2 → 3 份）")
bx = x + 56
for j, (lab, n, star) in enumerate([("A", 2, True), ("B", 1, False)]):
    yy = y + 82 + j * 50
    s.text(bx - 18, yy + 7, lab, "b", "end", "ink")
    for k in range(n):
        s.bar(bx + k * 82, yy, 74, "ink2" if lab == "A" else "panel3", h=14)
        if star:
            s.star(bx + k * 82 + 37, yy, 8)
# 4 mix cells
x, y = card(3, "混合細胞", "purity 隨機", "clone 比例隨機", "purity 0.8（8／10 顆）")
cols = ["c1"] * 4 + ["c2"] * 2 + ["c3"] * 2 + ["normal"] * 2
for k, c in enumerate(cols):
    s.cell(x + 64 + (k % 5) * 34, y + 82 + (k // 5) * 38, 14, c)
# 5 expected VAF
x, y = card(4, "算期望 VAF", "帶 SNV 的 copy ÷ 全部 copy", "每個 SNV 一個值", "8 份 ÷ 20 份 ＝ VAF 0.4", rnd=False)
fx = x + CW / 2
s.text(fx, y + 100, "帶 SNV 的 copy", "t", "middle", "mut")
s.line(fx - 80, y + 112, fx + 80, y + 112, "ink", 2.5)
s.text(fx, y + 140, "全部 copy", "t", "middle", "ink")
# 6 read counts
x, y = card(5, "產生 read 計數", "depth 隨機（Poisson）", "alt 隨機（Binomial）", "depth 15 → ref 9、alt 6")
for j in range(15):
    cx = x + 30 + j * 14
    if j >= 9:
        s.circle(cx, y + 110, 6, "mut")
    else:
        s.circle(cx, y + 110, 6, "on", "ink2", 1.6)
s.text(x + 30 + 4 * 14, y + 146, "ref 9", "s", "middle", "ink")
s.text(x + 30 + 12 * 14, y + 146, "alt 6", "s", "middle", "mut")

# flow arrows between cards
for i in (0, 1, 3, 4):
    x = X0 + (i % 3) * (CW + GX) + CW
    y = Y0 + (i // 3) * (CH + GY) + CH / 2
    s.arrow(x + 3, y, x + GX - 3, y, c="ink2", sw=3)
xr = X0 + 2 * (CW + GX) + CW / 2
s.path(f"M{xr} {Y0 + CH + 2} V{Y0 + CH + GY / 2} H{X0 + CW / 2} V{Y0 + CH + GY - 4}", "ink2", 3)
s.poly([(X0 + CW / 2, Y0 + CH + GY), (X0 + CW / 2 - 6, Y0 + CH + GY - 9), (X0 + CW / 2 + 6, Y0 + CH + GY - 9)], "ink2")

# outputs -----------------------------------------------------------------------------------------
OX = 3 * (CW + GX) + 6
OW = W - OX


def doc(x, y, w, h, title, rows, head):
    s.rect(x, y, w, h, "on", "cellline", r=8, sw=2)
    s.rect(x, y, w, 40, head, r=8)
    s.text(x + w / 2, y + 28, title, "h", "middle", "on")
    for j, r in enumerate(rows):
        s.text(x + 18, y + 72 + j * 30, f"・{r}", "s", "start", "ink")


doc(OX, Y0, OW, CH, "真值答案：演化樹", [], "c4")
tx = OX + 90
r0, n1, n2, n3 = (tx, Y0 + 62), (tx, Y0 + 110), (tx - 46, Y0 + 162), (tx + 46, Y0 + 162)
for a, b, c, n in [(r0, n1, 1, "500 個"), (n1, n2, 2, "250 個"), (n1, n3, 3, "250 個")]:
    s.line(*a, *b, "line2", 3)
s.circle(*r0, 11, "normal", "cellline", 1.5)
s.text(tx + 20, Y0 + 68, "正常細胞", "s", "start", "ink2")
for p_, c in [(n1, 1), (n2, 2), (n3, 3)]:
    s.circle(*p_, 15, COL[c], "cellline", 1.5)
s.star(tx, Y0 + 86, 8)
s.text(tx + 14, Y0 + 92, "500 個 SNV", "s", "start", "mut")
s.text(tx + 26, Y0 + 116, "clone 1  CCF 1.0", "s", "start", COL[1])
s.text(n2[0], n2[1] + 36, "clone 2", "s", "middle", COL[2])
s.text(n2[0], n2[1] + 58, "CCF 0.25", "s", "middle", COL[2])
s.text(n3[0] + 10, n3[1] + 36, "clone 3", "s", "middle", COL[3])
s.text(n3[0] + 10, n3[1] + 58, "CCF 0.25", "s", "middle", COL[3])
s.text(OX + OW - 16, Y0 + 150, "各枝 250 個 SNV", "s", "end", "mut")
doc(OX, Y0 + CH + GY, OW, 186, "bulk 模擬資料：SNV", [], "ink")
cols = [("SNV", 70), ("ref", 60), ("alt", 60), ("copy number", 120)]
ty, rh, tx0 = Y0 + CH + GY + 52, 26, OX + 10
for r_, row in enumerate([("SNV", "ref", "alt", "copy number"), ("SNV1", "9", "6", "2"), ("SNV2", "12", "3", "2"), ("…", "…", "…", "…")]):
    cx_ = tx0
    for k, (lab, w) in enumerate(cols):
        s.rect(cx_, ty + r_ * rh, w, rh, "panel3" if r_ == 0 else "on", "line", r=0, sw=1)
        s.text(cx_ + w / 2, ty + r_ * rh + 19, row[k], "s", "middle", "mut" if (k == 2 and 0 < r_ < 3) else "ink")
        cx_ += w
s.text(OX + OW / 2, ty + 4 * rh + 22, "＋ purity 0.8", "s", "middle", "ink")
# arrows from steps to outputs
s.arrow(X0 + 3 * (CW + GX) - GX + 3, Y0 + 90, OX - 3, Y0 + 90, c="c4", sw=3)
s.arrow(X0 + 3 * (CW + GX) - GX + 3, Y0 + CH + GY + 70, OX - 3, Y0 + CH + GY + 70, c="ink", sw=3)
# reconstruct and compare
cy = Y0 + CH + GY + 186 + 8
s.arrow(OX + OW / 2, Y0 + CH + GY + 188, OX + OW / 2, cy + 8, c="ink2", sw=3)
s.text(OX + OW / 2, cy + 30, "建樹軟體重建", "t", "middle", "ink")
s.path(f"M{OX + 10} {cy + 44} H{OX + OW - 10}", "line", 1)
s.text(OX + OW / 2, cy + 68, "再和真值答案比對", "t", "middle", "c4")
tag(s, W - 64, 22, "示意", "demo")
s.text(0, 24, "依 CONIPHER 模擬器程式整理；骰子＝隨機步驟", "s", "start", "ink2")

TITLE = "CONIPHER 模擬器：先造真值答案，再造 bulk 資料"
NOTES = ("這頁要看的是 CONIPHER 的模擬器怎麼同時做出真值答案和 bulk 資料。有骰子的步驟是隨機的，黃色框是一組例子參數。"
         "例子是 3 個 clone、1,000 個 SNV、主幹 50%、purity 0.8。"
         "第一步，隨機產生一棵樹：先隨機二分，再剪掉多餘的葉。第二步，把 SNV 放上樹枝：主幹放固定比例，其餘隨機切段分給各枝。"
         "到這裡，右上角的真值答案就是這棵演化樹：正常細胞先得到 500 個 SNV 變成 clone 1，CCF 1.0；再分出 clone 2 和 clone 3，各 250 個 SNV，CCF 都是 0.25。"
         "第三步，每個位點各自隨機發生 copy number 的 gain 或 loss；這個模擬器的 SNV 都放在 A 這一份。"
         "第四步，混合細胞：purity 隨機，各 clone 的比例也隨機。第五步，算每個 SNV 的期望 VAF，就是帶 SNV 的 copy 除以全部 copy。"
         "第六步，產生 read 計數：depth 和 alt 都是隨機產生，例如 depth 15，得到 ref 9、alt 6，得到右下角的 bulk 模擬資料：每個 SNV 一列 ref、alt、copy number，再加上 purity 0.8，也就是第一頁說的建樹輸入。"
         "最後把 bulk 資料交給建樹軟體重建，再和真值答案比對。")

write_page("conipher-sim", page("conipher-sim", TITLE, s, notes=NOTES))
