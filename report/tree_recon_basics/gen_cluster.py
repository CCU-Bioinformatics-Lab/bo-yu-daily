"""Page 3 (cluster): SNVs whose CCF values are close form one clone.

10 SNVs, CCF values 示意 (SNV1 = 1.0 from pages 1-2):
  clone 1 (about 1.0): SNV1 1.00, SNV4 0.95, SNV7 0.97, SNV9 0.90
  clone 2 (about 0.6): SNV2 0.62, SNV5 0.58, SNV8 0.65
  clone 3 (about 0.3): SNV3 0.28, SNV6 0.33, SNV10 0.30
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 620
s = S("cluster", W, H)

SNVS = [(1, 1.00, 1), (2, .62, 2), (3, .28, 3), (4, .95, 1), (5, .58, 2),
        (6, .33, 3), (7, .97, 1), (8, .65, 2), (9, .90, 1), (10, .30, 3)]
CLONE_COL = {1: "c1", 2: "c2", 3: "c3"}
X0, X1 = 110, 1090


def xpos(ccf):
    return X0 + ccf * (X1 - X0)


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


def axis(y):
    s.line(X0, y, X1, y, "ink2", 2.5)
    for v in (0, .5, 1.0):
        s.line(xpos(v), y - 6, xpos(v), y + 6, "ink2", 2.5)
        s.text(xpos(v), y + 30, f"{v:g}" if v else "0", "s", "middle")
    s.text(X1 + 46, y + 7, "CCF", "s", "start", "ink")


# 1. each SNV has a CCF ------------------------------------------------------------------
s.rect(0, 0, W, 150, "panel", r=12)
badge(26, 30, 1)
s.text(50, 38, "每個 SNV 都有一個 CCF（上一頁的轉換）", "h")
for i, (n, ccf, _) in enumerate(SNVS):
    cx = 70 + i * 117
    s.star(cx, 82, 13)
    s.text(cx, 116, f"SNV{n}", "s", "middle", "mut")
    s.text(cx, 140, f"{ccf:.2f}", "s", "middle", "ink")
tag(s, 1110, 36, "示意", "demo")

# 2. place them on the CCF line -----------------------------------------------------------
Y2 = 172
s.rect(0, Y2, W, 176, "panel", r=12)
badge(26, Y2 + 30, 2)
s.text(50, Y2 + 38, "放到 CCF 數線上", "h")
ay = Y2 + 118
axis(ay)
for n, ccf, _ in SNVS:
    s.star(xpos(ccf), ay - 22, 10)
s.text(xpos(1.0), ay - 46, "SNV1", "s", "middle", "mut")

# 3. close CCF values form one clone -----------------------------------------------------------
Y3 = 370
s.rect(0, Y3, W, H - Y3, "panel", r=12)
badge(26, Y3 + 30, 3)
s.text(50, Y3 + 38, "CCF 相近的 SNV 併成一群＝一個 clone", "h")
ay = Y3 + 140
for c in (3, 2, 1):
    vals = [ccf for _, ccf, k in SNVS if k == c]
    lo, hi = xpos(min(vals)), xpos(max(vals))
    cx, rx = (lo + hi) / 2, (hi - lo) / 2 + 34
    s.raw(f'<ellipse cx="{cx:.1f}" cy="{ay - 22}" rx="{rx:.1f}" ry="30" '
          f'style="fill:var(--{CLONE_COL[c]});fill-opacity:.25;stroke:var(--{CLONE_COL[c]});stroke-width:3"/>')
    s.text(cx, ay - 64, f"clone {c}", "b", "middle", CLONE_COL[c])
    mean = sum(vals) / len(vals)
    s.text(cx, ay + 70, f"{len(vals)} 個 SNV", "s", "middle", "ink")
    s.text(cx, ay + 96, f"CCF 約 {mean:.1f}", "s", "middle", "ink")
axis(ay)
for n, ccf, _ in SNVS:
    s.star(xpos(ccf), ay - 22, 10)

TITLE = "CCF 相近的 SNV 併成一個 clone群"
NOTES = ("這頁要看的是：每個 SNV 轉成 CCF 之後，CCF 相近的 SNV 會被併成一群，一群就是一個 clone。"
         "舉個例子，上面有 10 個 SNV，每個都有一個 CCF，SNV1 就是上一頁算出的 1.0。"
         "中間把它們放到 0 到 1 的 CCF 數線上，可以看到星星擠成三堆。"
         "下面把擠在一起的併成一群：綠色 clone 1 有 4 個 SNV，CCF 約 1.0；紫色 clone 2 有 3 個 SNV，CCF 約 0.6；"
         "黃色 clone 3 有 3 個 SNV，CCF 約 0.3。同一群的 SNV 被看成是同一批細胞帶的突變。")

write_page("cluster", page("cluster", TITLE, s, notes=NOTES))
