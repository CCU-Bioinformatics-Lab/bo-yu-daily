"""sim-richness (BRIEF.md 第 3 頁): clean simulation (left) vs simulation closer to a real tumour (right).

Pictures with one short label each (user 2026-12-19: first no text, then 「加上簡單文字辨別」). Both sides use the same positions so each picture compares with its twin.
Top: cell group (purity), one cell with HP bars (copy-number change), reads on HP1 (read errors, fake SNV).
Bottom: the same 3-clone tree, fully rebuilt (left) vs one branch pale and dashed = not fully rebuilt (right), plus a patient.
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 580
s = S("sim-richness", W, H)
CY, TY = 112, 432                 # centre line of the top row / the trees
LEFT, RIGHT = 6, 622              # x origin of each side (each side is 572 wide)


def big_cell(ox, real):
    """HP1 with a SNV and HP2; real = HP1 gained (the star is copied with it) and HP2 lost."""
    snv = [(-16, 15, "mut")]
    if real:
        icons.hp_cell(s, ox + 294, CY, 82, [("hp1", snv), ("hp1", snv), ("gone", [])], 104, 20, 38, sw=5, pad=2, r_gone=4, sw_gone=2.5)
        icons.bolt(s, ox + 374, CY - 78, 1.35)
    else:
        icons.hp_cell(s, ox + 294, CY, 82, [("hp1", snv), ("hp2", [])], 104, 20, 44, sw=5)


def reads(ox, real):
    x0, w = ox + 412, 160
    top = CY - 62
    s.bar(x0, top, w, "hp1", 20)
    sx, fx = x0 + 50, x0 + 118                    # real SNV, fake SNV
    s.star(sx, top, 15, "mut")
    if real:
        icons.weak_star(s, fx, top, 15)
    spans = [(6, 140), (20, 158), (0, 128), (14, 150), (4, 156)]
    errs = {0: (82,), 1: (100, 144), 2: (22, 94), 3: (84,), 4: (78, 112)}
    for j, (a, b) in enumerate(spans):
        y = CY - 26 + j * 27
        icons.read_line(s, x0 + a, x0 + b, y, sw=3)
        if j != 3:
            icons.read_dot(s, sx, y, True, alt_r=7.5)
        if real:
            for e in errs[j]:
                icons.read_error(s, x0 + e, y)
            if j == 3:
                icons.read_dot(s, fx, y, True, alt_r=7.5)


def tree(ox, real):
    r = 33
    n, m, a, b = (ox + 42, TY), (ox + 212, TY), (ox + 382, TY - 72), (ox + 382, TY + 72)
    for p, q, ev in ((n, m, True), (m, a, True), (m, b, False)):
        weak = real and q == b                    # harder side: this branch is not recovered with confidence
        icons.edge(s, p, q, r + (4 if weak else 0), sw=2 if weak else 8, c="line2" if weak else "ink2", dash=weak)

        def at(f):
            return p[0] + (q[0] - p[0]) * f, p[1] + (q[1] - p[1]) * f
        s.star(*at(.39 if real and ev else .5), 14, "mut")
        if real and ev:
            icons.bolt(s, *at(.63), 1.35)
    for (x, y), col in ((n, "normal"), (m, "c1"), (a, "c2"), (b, "c3")):
        icons.node(s, x, y, r, col, rim="cellline", op=.4 if real and col == "c3" else None)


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
    icons.cell_group(s, ox + 94, CY, normal={1, 4, 6, 8} if real else ())
    big_cell(ox, real)
    reads(ox, real)
    s.arrow(ox + 294, 252, ox + 294, 308, None, "line2", 13, head=27)
    tree(ox, real)
    labels(ox, real)
icons.patient(s, RIGHT + 508, TY - 105)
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
