"""sim-richness (BRIEF.md 第 3 頁): clean simulation (left) vs simulation closer to a real tumour (right).

Pictures with one short label each (user 2026-12-19: first no text, then 「加上簡單文字辨別」). Both sides use the same positions so each picture compares with its twin.
Top: cell group (purity), one cell with HP bars (copy-number change), reads on HP1 (read errors, fake SNV).
Bottom: the same 3-clone tree, fully rebuilt (left) vs one branch pale and dashed = not fully rebuilt (right), plus a patient.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 580
s = S("sim-richness", W, H)
CY, TY = 112, 432                 # centre line of the top row / the trees
LEFT, RIGHT = 6, 622              # x origin of each side (each side is 572 wide)


def bolt(x, y, sc=1.0):
    """Red lightning bolt (ICONS.md: a copy-number event happens here)."""
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], "mut", "on", 1.5)


def pale_star(x, y, r):
    """Unreliable SNV (ICONS.md): the red star at 30% opacity."""
    pts = []
    for i in range(10):
        rr, a = (r if i % 2 == 0 else r * .45), -math.pi / 2 + i * math.pi / 5
        pts.append((x + rr * math.cos(a), y + rr * math.sin(a)))
    s.poly(pts, "on")             # white backing, so the pale red also reads on the blue bar
    s.poly(pts, "mut", op=.3)


def cells(ox, real):
    """Ten cells, rows 3-4-3. real = four of them are normal (grey)."""
    cols = ["c1", "c2", "c1", "c3", "c1", "c2", "c1", "c1", "c3", "c2"]
    grey = {1, 4, 6, 8} if real else set()
    r, step, i = 22, 48, 0
    for row, n in enumerate((3, 4, 3)):
        for k in range(n):
            x = ox + 94 + (k - (n - 1) / 2) * step
            s.circle(x, CY + (row - 1) * 43, r, "normal" if i in grey else cols[i], "cellline", 1.5)
            i += 1


def big_cell(ox, real):
    cx, bw, bh = ox + 294, 104, 20
    s.circle(cx, CY, 82, "on", "c1", 5)
    x0 = cx - bw / 2
    if not real:
        s.bar(x0, CY - 22, bw, "hp1", bh)
        s.star(x0 + 36, CY - 22, 15, "mut")
        s.bar(x0, CY + 22, bw, "hp2", bh)
        return
    for y in (CY - 38, CY):                       # HP1 gained: the star is copied with it
        s.bar(x0, y, bw, "hp1", bh)
        s.star(x0 + 36, y, 15, "mut")
    s.rect(x0, CY + 38 - bh / 2 - 2, bw, bh + 4, None, "mut", r=4, dash=True, sw=2.5)   # HP2 lost
    bolt(cx + 80, CY - 78, 1.35)


def reads(ox, real):
    x0, w = ox + 412, 160
    top = CY - 62
    s.bar(x0, top, w, "hp1", 20)
    sx, fx = x0 + 50, x0 + 118                    # real SNV, fake SNV
    s.star(sx, top, 15, "mut")
    if real:
        pale_star(fx, top, 15)
    spans = [(6, 140), (20, 158), (0, 128), (14, 150), (4, 156)]
    errs = {0: (82,), 1: (100, 144), 2: (22, 94), 3: (84,), 4: (78, 112)}
    for j, (a, b) in enumerate(spans):
        y = CY - 26 + j * 27
        s.line(x0 + a, y, x0 + b, y, "ink", 3)
        if j != 3:
            s.circle(sx, y, 7.5, "mut")
        if real:
            for e in errs[j]:
                s.circle(x0 + e, y, 5, "unphased")
            if j == 3:
                s.circle(fx, y, 7.5, "mut")


def tree(ox, real):
    r = 33
    n, m, a, b = (ox + 42, TY), (ox + 212, TY), (ox + 382, TY - 72), (ox + 382, TY + 72)
    for p, q, ev in ((n, m, True), (m, a, True), (m, b, False)):
        d = math.hypot(q[0] - p[0], q[1] - p[1])
        ux, uy = (q[0] - p[0]) / d, (q[1] - p[1]) / d
        weak = real and q == b                    # harder side: this branch is not recovered with confidence
        g = r + (4 if weak else 0)
        s.line(p[0] + ux * g, p[1] + uy * g, q[0] - ux * g, q[1] - uy * g,
               "line2" if weak else "ink2", 2 if weak else 8, dash=weak)

        def at(t):
            return p[0] + ux * d * t, p[1] + uy * d * t
        s.star(*at(.39 if real and ev else .5), 14, "mut")
        if real and ev:
            bolt(*at(.63), 1.35)
    for (x, y), col in ((n, "normal"), (m, "c1"), (a, "c2"), (b, "c3")):
        s.circle(x, y, r, col, "cellline", 2, op=.4 if real and col == "c3" else None)


def patient(ox):
    px, ph = ox + 508, 210
    py = TY - ph / 2
    s.person(px, py, ph, "panel3", "line2")
    for dx, dy, c in ((-12, -6, "c1"), (12, -6, "c2"), (0, 15, "c3")):
        s.circle(px + dx, py + 112 + dy, 10, c, "cellline", 1.2)


def labels(ox, real):
    """One short label under each picture, same place on both sides."""
    a, b, c, d, e = (("混入正常細胞", "拷貝數改變", "有讀錯（灰點）", "較難重建完整", "接近真實") if real
                  else ("全是癌細胞", "父母各 1 條，只有 SNV", "沒有讀錯", "容易重建回來", "離真實遠"))
    s.text(ox + 94, 228, a, "b", "middle", "ink")
    s.text(ox + 294, 228, b, "b", "middle", "ink")
    s.text(ox + 492, 228, c, "b", "middle", "ink")
    s.text(ox + 130, 518, d, "h", "middle", "ink")
    s.text(ox + 130, 550, e, "h", "middle", "ink")
    if real:
        s.text(ox + 412 + 118, 24, "假 SNV", "b", "middle", "mut")


for ox, real in ((LEFT, False), (RIGHT, True)):
    cells(ox, real)
    big_cell(ox, real)
    reads(ox, real)
    s.arrow(ox + 294, 252, ox + 294, 308, None, "line2", 13, head=27)
    tree(ox, real)
    labels(ox, real)
patient(RIGHT)
s.text(RIGHT + 508, 566, "真實病人", "b", "middle", "ink")
s.line(600, 6, 600, H - 6, "ink", 3)

LABEL = "左邊是乾淨的模擬，右邊是接近真實腫瘤的模擬"
NOTES = ("這頁是示意圖。左邊是乾淨的模擬：全部是癌細胞，爸爸媽媽的染色體各一條，只有 SNV 突變，也沒有讀錯，"
         "所以演化樹容易重建回來，但是離真實腫瘤很遠。"
         "右邊接近真實：混進正常細胞，染色體有多有少，read 有讀錯，還有假的 SNV。"
         "這些讓重建變難，樹可能只有一部分有把握，右下那條虛線就是沒把握的分支。"
         "我們自己的五十棵樹也是這樣：沒考慮讀錯的做法，群數對從 41 到 45 棵掉到 12 棵；"
         "把讀錯算進模型後，回到 42 到 44 棵。所以方法要在右邊這種條件下也做得好，用在真實資料才比較可信。")

if __name__ == "__main__":
    write_page("sim-richness", page("sim-richness", LABEL, s, notes=NOTES, label=LABEL))
    print("notes chars:", len(NOTES))
