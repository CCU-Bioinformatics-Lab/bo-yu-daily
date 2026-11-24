"""Page 7 (summary): the difficulties of tree reconstruction, one per step, all from pages 2-6 (no new content).

Steps and difficulties:
  VAF -> CCF   : CCF inaccurate (few reads, purity, copy number)          pages 2, 5
  SNV clusters : close CCFs merge (0.60 + 0.55 -> about 0.58)             pages 3, 5
  tree         : linear and branching trees both legal                     pages 4, 5
  pick one     : one sample cannot remove trees; slow search; user unsure page 6
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 556
s = S("summary", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}
CW, GAP = 276, 32
XS = [i * (CW + GAP) for i in range(4)]
STEPS = ["VAF 轉 CCF", "SNV 分群", "排成樹", "選出一棵"]
PROBS = ["CCF 估不準", "clone 數算錯", "樹不唯一", "選不出真的樹"]
PAGES = ["第 3、6 頁", "第 4、6 頁", "第 5、6 頁", "第 7 頁"]


def linear(x, y, r=11, gap=34, labels=False):
    pts = [(x, y), (x, y + gap), (x, y + 2 * gap)]
    s.line(*pts[0], *pts[2], "line2", 3)
    for p, c, v in zip(pts, (1, 2, 3), ("1.0", "0.6", "0.3")):
        s.circle(*p, r, COL[c], "cellline", 1.5)
        if labels:
            s.text(p[0] - 18, p[1] + 6, v, "s", "end", COL[c])


def branch(x, y, r=11, dx=26, gap=56, labels=False):
    a, b, c = (x, y), (x - dx, y + gap), (x + dx, y + gap)
    s.line(*a, *b, "line2", 3)
    s.line(*a, *c, "line2", 3)
    for p, k in zip((a, b, c), (1, 2, 3)):
        s.circle(*p, r, COL[k], "cellline", 1.5)
    if labels:
        s.text(a[0] + 18, a[1] + 6, "1.0", "s", "start", COL[1])
        s.text(b[0], b[1] + 32, "0.6", "s", "middle", COL[2])
        s.text(c[0], c[1] + 32, "0.3", "s", "middle", COL[3])


# step row ----------------------------------------------------------------------------------------------
for i, (x, name) in enumerate(zip(XS, STEPS)):
    s.rect(x, 0, CW, 60, "ink", r=10)
    s.text(x + CW / 2, 38, f"{i + 1}  {name}", "h", "middle", "on")
    if i < 3:
        s.arrow(x + CW + 4, 30, x + CW + GAP - 4, 30, c="ink2", sw=3)
    s.arrow(x + CW / 2, 64, x + CW / 2, 92, c="mut", sw=3)

# difficulty cards ------------------------------------------------------------------------------------
for i, x in enumerate(XS):
    s.rect(x, 96, CW, 390, "panel", "mut", r=12, sw=2)
    s.text(x + CW / 2, 136, PROBS[i], "h", "middle", "mut")
    s.text(x + CW / 2, 470, PAGES[i], "s", "middle", "ink2")

# 1. CCF inaccurate: wide range on the CCF line
x = XS[0]
lx0, lx1 = x + 30, x + CW - 44
s.line(lx0, 232, lx1, 232, "ink2", 2.5)
for v in (0, .5, 1):
    xv = lx0 + v * (lx1 - lx0)
    s.line(xv, 226, xv, 238, "ink2", 2.5)
    s.text(xv, 260, f"{v:g}", "s", "middle")
s.text(lx1 + 8, 238, "CCF", "s", "start", "ink")
s.rect(lx0 + .35 * (lx1 - lx0), 190, .5 * (lx1 - lx0), 22, "mut", None, r=11, op=.25)
s.star(lx0 + .6 * (lx1 - lx0), 201, 12)
for j, t in enumerate(["read 太少", "purity 估錯", "copy number 估錯"]):
    s.text(x + 30, 320 + j * 34, f"・{t}", "t", "start", "ink")

# 2. close clones merge
x = XS[1]
cx = x + 60
for c, off, v in ((2, 0, "0.60"), (3, 54, "0.55")):
    s.circle(cx + off, 230, 22, COL[c], "cellline", 1.5)
    s.text(cx + off, 276, v, "s", "middle", COL[c])
s.arrow(cx + 92, 230, cx + 126, 230, c="ink2", sw=3)
mx, my = cx + 166, 230
s.raw(f'<path d="M{mx} {my - 22} A22 22 0 0 0 {mx} {my + 22} Z" style="fill:var(--c2)"/>')
s.raw(f'<path d="M{mx} {my - 22} A22 22 0 0 1 {mx} {my + 22} Z" style="fill:var(--c3)"/>')
s.text(mx, 276, "約 0.58", "s", "middle", "ink")
s.text(x + CW / 2, 340, "CCF 相近的兩群", "t", "middle", "ink")
s.text(x + CW / 2, 372, "被併成一群", "t", "middle", "ink")
s.text(x + CW / 2, 404, "→ 少算 clone", "t", "middle", "mut")

# 3. both trees legal
x = XS[2]
linear(x + 80, 186, labels=True)
s.text(x + 138, 230, "≈", "big", "middle", "ink")
branch(x + 200, 186, labels=True)
s.text(x + CW / 2, 340, "同一組 CCF", "t", "middle", "ink")
s.text(x + CW / 2, 372, "直線樹、分支樹都合法", "t", "middle", "ink")
s.text(x + CW / 2, 404, "→ 樹形分不出來", "t", "middle", "mut")

# 4. cannot pick the true tree
x = XS[3]
linear(x + 56, 190, 10, 30)
s.text(x + 96, 230, "?", "big", "middle", "mut")
branch(x + 146, 190, 10, 22, 50)
s.text(x + 190, 230, "?", "big", "middle", "mut")
s.person(x + 232, 190, 62)
s.text(x + CW / 2, 340, "通常只有 1 份樣本", "t", "middle", "ink")
s.text(x + CW / 2, 372, "探索很花時間", "t", "middle", "ink")
s.text(x + CW / 2, 404, "→ 不知道哪棵是真的", "t", "middle", "mut")

# error flows downstream
s.arrow(XS[0] + 40, H - 14, XS[3] + CW - 90, H - 14, c="mut", sw=3, dash=True)
s.text(W / 2, H - 26, "上一步的誤差，一路影響下一步", "s", "middle", "mut")
tag(s, W - 64, H - 12, "示意", "demo")

TITLE = "重建演化樹的困難：CCF 估不準，一路影響 clone 數和樹形"
NOTES = ("這頁總結前面看到的困難。上面是重建的四個步驟：VAF 轉成 CCF、SNV 分群、排成樹、選出一棵。每一步各有一個困難。"
         "第一步，CCF 估不準，原因是 read 太少、purity 估錯、copy number 估錯。"
         "第二步，CCF 相近的兩群，例如 0.60 和 0.55，會被併成一群，少算一個 clone。"
         "第三步，同一組 CCF，例如 1.0、0.6、0.3，直線樹和分支樹都合法，樹形分不出來。"
         "第四步，真實資料通常只有一份樣本，沒辦法用多樣本刪樹，探索又很花時間，最後使用者不知道哪一棵才是真的。"
         "而且上一步的誤差會一路影響下一步：CCF 估不準，就更容易分錯群、排出更多合法的樹。")

write_page("summary", page("summary", TITLE, s, notes=NOTES))
