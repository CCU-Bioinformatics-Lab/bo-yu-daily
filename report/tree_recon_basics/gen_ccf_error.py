"""Page 5 (ccf-error): tree tools work to give each SNV an accurate CCF; CCF error feeds the clone-count
and the degeneracy (many legal trees) problems.

Columns (all 示意):
  1 what makes CCF inaccurate: few reads, purity wrong, copy number wrong
  2 the SNV's CCF becomes a range; the tool's job is to narrow it (SNV1 is 1.0 on page 2; here a generic SNV)
  3 two knock-on problems: close clones merge (clone count wrong), more trees pass the check (degeneracy)
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 576
PH = 470  # panel height; the strip below lists the tools
s = S("ccf-error", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


def panel(x, w, n, title):
    s.rect(x, 0, w, PH, "panel", r=12)
    badge(x + 26, 30, n)
    s.text(x + 50, 38, title, "h")


def band(x0, x1, y, col, op=.3, h=22):
    s.rect(x0, y - h / 2, x1 - x0, h, col, None, r=h / 2, op=op)


# 1. what makes CCF inaccurate -----------------------------------------------------------------
panel(0, 330, 1, "CCF 估不準的原因")
y = 100
# few reads
for j, (dx, w) in enumerate([(0, 90), (30, 80), (10, 100)]):
    s.rect(30 + dx, y - 24 + j * 16, w, 8, "panel3", r=4)
s.circle(85, y - 20, 5, "mut")
s.text(148, y - 6, "read 太少", "t", "start", "ink")
s.text(148, y + 20, "VAF 隨機誤差大", "s")
y = 215
s.cell(50, y - 10, 18, "c1", stars=("mut",))
s.cell(92, y - 10, 18, "normal")
s.text(71, y + 40, "?", "big", "middle", "mut")
s.text(148, y - 6, "purity 估錯", "t", "start", "ink")
s.text(148, y + 20, "正常細胞算錯", "s")
y = 340
s.bar(30, y - 26, 96, "hp1", h=12)
s.bar(30, y - 6, 96, "hp2", h=12)
s.bar(30, y + 14, 96, "hp2", h=12, dash=True)
s.text(148, y - 6, "copy number 估錯", "t", "start", "ink")
s.text(148, y + 20, "DNA 份數算錯", "s")
s.arrow(334, PH / 2, 362, PH / 2, c="ink2", sw=3)

# 2. CCF becomes a range ---------------------------------------------------------------------------
X2, W2 = 366, 400
panel(X2, W2, 2, "軟體的工作：把 CCF 估準")
lx0, lx1 = X2 + 40, X2 + W2 - 60


def line(y):
    s.line(lx0, y, lx1, y, "ink2", 2.5)
    for v in (0, .5, 1):
        xv = lx0 + v * (lx1 - lx0)
        s.line(xv, y - 6, xv, y + 6, "ink2", 2.5)
        s.text(xv, y + 30, f"{v:g}", "s", "middle")
    s.text(lx1 + 12, y + 7, "CCF", "s", "start", "ink")


def xv(v):
    return lx0 + v * (lx1 - lx0)


s.text(X2 + 40, 86, "估不準：範圍很寬", "t", "start", "mut")
line(150)
band(xv(.35), xv(.85), 122, "mut", .25)
s.star(xv(.6), 122, 12)
s.arrow(X2 + W2 / 2, 200, X2 + W2 / 2, 240, c="ink2", sw=3)
s.text(X2 + W2 / 2 + 16, 228, "軟體想做的", "s")
s.text(X2 + 40, 280, "估準：範圍很窄", "t", "start", "c4")
line(366)
band(xv(.55), xv(.65), 336, "c4", .35)
s.star(xv(.6), 336, 12)
s.arrow(X2 + W2 + 4, PH / 2, X2 + W2 + 30, PH / 2, c="ink2", sw=3)

# 3. knock-on problems -------------------------------------------------------------------------------
X3 = X2 + W2 + 34
W3 = W - X3
panel(X3, W3, 3, "估不準 → 兩個建樹問題")
# 3a clone count
s.text(X3 + 24, 92, "clone 數算錯", "b", "start", "ink")
cx = X3 + 70
for c, off, v in ((2, 0, "0.60"), (3, 56, "0.55")):
    s.circle(cx + off, 130, 22, COL[c], "cellline", 1.5)
    s.text(cx + off, 176, v, "s", "middle", COL[c])
s.arrow(cx + 110, 130, cx + 150, 130, c="ink2", sw=3)
mx, my = cx + 192, 130
s.raw(f'<path d="M{mx} {my - 22} A22 22 0 0 0 {mx} {my + 22} Z" style="fill:var(--c2)"/>')
s.raw(f'<path d="M{mx} {my - 22} A22 22 0 0 1 {mx} {my + 22} Z" style="fill:var(--c3)"/>')
s.text(mx + 34, my + 7, "併成 1 群", "s", "start", "ink")
s.text(mx, 176, "約 0.58", "s", "middle", "ink")
s.text(X3 + 24, 208, "CCF 相近 → 2 群併成 1 群，少算 clone", "s")
# 3b degeneracy
s.line(X3 + 20, 226, X3 + W3 - 20, 226, "line", 2)
s.text(X3 + 24, 256, "樹不唯一（退化）", "b", "start", "ink")


CCF_TXT = {1: "1.0", 2: "0.6", 3: "0.3"}


def mini_linear(x, y):
    pts = [(x, y), (x, y + 44), (x, y + 88)]
    s.line(*pts[0], *pts[2], "line2", 3)
    for p, c in zip(pts, (1, 2, 3)):
        s.circle(*p, 13, COL[c], "cellline", 1.5)
        s.text(p[0] - 20, p[1] + 7, CCF_TXT[c], "s", "end", COL[c])


def mini_branch(x, y):
    a, b, c = (x, y), (x - 30, y + 70), (x + 30, y + 70)
    s.line(*a, *b, "line2", 3)
    s.line(*a, *c, "line2", 3)
    for p, k in zip((a, b, c), (1, 2, 3)):
        s.circle(*p, 13, COL[k], "cellline", 1.5)
    s.text(a[0] + 20, a[1] + 7, CCF_TXT[1], "s", "start", COL[1])
    s.text(b[0], b[1] + 36, CCF_TXT[2], "s", "middle", COL[2])
    s.text(c[0], c[1] + 36, CCF_TXT[3], "s", "middle", COL[3])


mini_linear(X3 + 110, 284)
s.text(X3 + 160, 336, "≈", "big", "middle", "ink")
mini_branch(X3 + 230, 284)
s.text(X3 + 24, 418, "CCF 有誤差時，", "s")
s.text(X3 + 24, 444, "更多棵樹都算合法，更難選", "s")
tag(s, W - 70, 30, "示意", "demo")

# tools that turn VAF into CCF and build the tree (under the middle panel) ---------------------------
SY = PH + 16
s.rect(0, SY, W, H - SY, "panel2", r=12)
s.arrow(X2 + W2 / 2, PH + 2, X2 + W2 / 2, SY + 10, c="ink2", sw=3)
s.text(W / 2, SY + 32, "把 VAF 轉成 CCF、再建樹的軟體", "b", "middle", "ink")
s.text(W / 2, SY + 70, "PhyClone（2025）　PhyloWGS（2015）　CONIPHER（2024）", "t", "middle", "ink")


TITLE = "重建軟體的核心：把每個 SNV 的 CCF 估準"
NOTES = ("這頁要看的是：重建演化樹的軟體，主要工作是把每個 SNV 的 CCF 估準，因為 CCF 估錯會一路影響到樹。"
         "左邊是 CCF 估不準的三個原因：read 太少，VAF 的隨機誤差大；purity 估錯，正常細胞算錯；copy number 估錯，DNA 份數算錯。"
         "中間是同一個 SNV：估不準時，它的 CCF 是一段很寬的範圍；軟體想做的是把範圍縮窄。"
         "右邊是估不準帶來的兩個建樹問題。第一，clone 數算錯：本來是紫色和黃色兩群，CCF 分別是 0.60 和 0.55，很接近；CCF 估不準時分不開，被併成 CCF 約 0.58 的一群，少算一個 clone。"
         "第二，樹不唯一，也就是退化：同樣是 CCF 1.0、0.6、0.3，上一頁看到直線樹和分支樹都合法，CCF 有誤差時，能通過檢查的樹更多，更難選出真的那棵。"
         "最下面列出三個會先把 VAF 轉成 CCF、再建樹的軟體：PhyClone、PhyloWGS 和 CONIPHER。")

write_page("ccf-error", page("ccf-error", TITLE, s, notes=NOTES))
