"""12-09 deck page 8 (sub-sc): Miles 2020 and Morita 2020 in the page-6/7 workflow style.

User 2026-12-06: 把每一組資料集的 subclone 分析過程製作到報告中，圖片說明就好。
User 2026-12-07: 第八頁單細胞也統一成 subclone 數，改成像六七頁那樣的流水線風格.
Stage header row (tumour sample | sequencing | mutation calling | tree reconstruction | output), two lanes;
every lane ends in the same white "subclone 數" circle as pages 6-7.
Facts (BRIEF.md 第 6–8 頁; lab_report/sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones/,
2026-12-06_five_datasets_method_check/):
- Miles: Tapestri, 31-gene panel, 111 samples re-analysed; each cell called per mutation (het / hom separate);
  clone = cells with the same combination, bootstrap 95% lower bound >= 10 cells; WT cells not a clone;
  subclones = clones - 1.
- Morita: Tapestri, 19 or 37-gene panel, median 6,102 cells per sample, 123 AML patients; SCITE tree
  (error 1%, dropout = platform allele dropout). Re-analysis: clones = leaves; subclones = leaves - 1.
Mutation names M1-M4, cell genotypes and counts are a demo (said in the notes).
"""
from slidekit import S, page, write_page, docfile, lib, SIZES, MIX, cellc

W, H = 1200, 566
s = S("sub-sc", W, H)

COL = {"tum": (16, 140), "seq": (160, 250), "snv": (272, 500), "rec": (528, 892), "out": (908, 1184)}
HEAD = [("tum", "腫瘤樣本"), ("seq", "定序"), ("snv", "突變偵測"), ("rec", "演化樹重建"), ("out", "輸出")]
STAGE_C = {"tum": "c6", "seq": "ink2", "snv": "mut", "rec": "c5", "out": "c4"}
LANES = [(56, 286), (300, 562)]
GREY, RED, WHITE = "#BCC7C0", "#D23A2E", "#FFFFFF"


def cx(k):
    return sum(COL[k]) / 2


def chip(x, y, text, stage, w=None, h=30):
    w = w or lib.width(text, SIZES["s"]) + 22
    s.rect(x, y, w, h, STAGE_C[stage], None, r=h / 2, op=0.16)
    s.rect(x, y, 5, h, STAGE_C[stage], None, r=2)
    s.text(x + w / 2 + 2, y + h / 2 + 6.5, text, "s", "middle", "ink")
    return (x, y, w, h)


def tissue(x, y, label):
    """Sample: a soft blob with mixed cells (ICONS 細胞)."""
    s.raw(f'<ellipse cx="{x}" cy="{y}" rx="58" ry="44" fill="#F6E3EA" stroke="#C2497A" stroke-width="2"/>')
    pts = [(-30, -16), (-6, -22), (18, -16), (36, 2), (-38, 8), (-14, 2), (10, 6), (-22, 26), (4, 28), (26, 22)]
    for i, (dx, dy) in enumerate(pts):
        cellc(s, x + dx, y + dy, MIX[i % len(MIX)], r=10)
    s.text(x, y + 70, label, "s", "middle", "ink2")


def scfile(x, y, label):
    """Single-cell DNA sequencing file (Tapestri; user 2026-12-07: label 單細胞 DNA 定序)."""
    docfile(s, x - 42, y - 42, w=84, h=84)
    s.text(x, y - 4, "單細胞", "s", "middle", "ink2")
    s.text(x, y + 20, "DNA 定序", "s", "middle", "ink2")
    if label:
        s.text(x, y + 66, label, "s", "middle", "ink2")
    return (x - 42, y - 42, 84, 84)


def matrix(x0, ytop, rows, names):
    """Genotype table: one row = one cell, one box = one panel mutation, red = carries it."""
    for j, nm in enumerate(names):
        s.text(x0 + 38 + j * 50 + 20, ytop - 8, nm, "s", "middle", "ink2")
    for i, row in enumerate(rows):
        y = ytop + i * 26
        cellc(s, x0 + 12, y + 11, GREY, r=10)
        for j, v in enumerate(row):
            s.rect(x0 + 38 + j * 50, y + 1, 40, 20, "mut" if v else "on", "line2", r=3, sw=1.2)
    return x0 + 38 + len(names) * 50


def subc(x, y, n):
    """Unified end point of every lane: the subclone count."""
    s.circle(x, y, 26, "on", "ink", 3)
    s.text(x, y + 8, n, "big", "middle", "ink")
    s.text(x, y + 54, "subclone 數", "s", "middle", "ink")


def count(x, y, n, label):
    s.circle(x, y, 26, "panel3", "ink2", 2.5)
    s.text(x, y + 8, n, "big", "middle", "ink")
    s.text(x, y + 54, label, "s", "middle", "ink2")


# header row ------------------------------------------------------------------------------------------------------
for k, t in HEAD:
    x0, x1 = COL[k]
    s.text(cx(k), 26, t, "h", "middle", "ink")
    s.rect(x0, 38, x1 - x0, 5, STAGE_C[k], None, r=2)
for i in range(len(HEAD) - 1):
    a, b = HEAD[i][0], HEAD[i + 1][0]
    s.arrow(COL[a][1] + 2, 40, COL[b][0] - 2, 40, c="line2", sw=2, head=7)
for y0, y1 in LANES:
    s.rect(4, y0, W - 8, y1 - y0, "panel", None, r=12, op=0.45)

CX, SX = COL["out"][0] + 88, COL["out"][0] + 232

# Miles 2020 lane -------------------------------------------------------------------------------------------------
y0, y1 = LANES[0]
s.text(16, y0 + 26, "Miles 2020・骨髓疾病（111 個樣本）", "b", "start", "ink")
mid = (y0 + y1) / 2 + 10
tissue(cx("tum"), mid - 8, "1 個樣本")
f = scfile(cx("seq"), mid - 8, None)   # user 2026-12-07: no gene count under Miles
s.arrow(cx("tum") + 60, mid - 8, f[0] - 4, mid - 8, c="ink2", sw=2, head=7)
MX0 = COL["snv"][0] + 20
mx1 = matrix(MX0, mid - 70, [(1, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 0), (1, 0, 1)], ["SNV1", "SNV2", "SNV3"])   # user 2026-12-07: M -> SNV
s.arrow(f[0] + f[2] + 2, mid - 8, MX0 - 4, mid - 8, c="ink2", sw=2, head=7)
LY = y1 - 22                                                              # user 2026-12-07: legend wording
cellc(s, MX0 + 12, LY - 6, GREY, r=10)
s.text(MX0 + 28, LY, "＝單細胞", "s", "start", "ink2")
s.rect(MX0 + 118, LY - 14, 22, 16, "mut", "line2", r=3, sw=1.2)
s.text(MX0 + 146, LY, "＝SNV 突變", "s", "start", "ink2")
# clones = same combination; >= 10 cells (user 2026-12-07: WT box removed)
BOXES = [("SNV1", "c1", "#2EA57F"), ("SNV1 SNV2", "c5", "#1E9BB8"), ("SNV1 SNV3", "c3", "#D8A31E")]
BX0, BW, BG = COL["rec"][0] + 16, 118, 8
s.arrow(mx1 + 2, mid - 8, BX0 - 4, mid - 8, c="c5", sw=2.5, head=8)
s.text(BX0 + 1.5 * BW + BG, mid - 54, "相同組合＝1 個 clone", "b", "middle", "ink")
for k, (lab, col, hexc) in enumerate(BOXES):
    bx = BX0 + k * (BW + BG)
    if col:
        s.rect(bx, mid - 38, BW, 70, col, None, r=12, op=0.14)
        s.rect(bx, mid - 38, BW, 70, None, col, r=12, sw=2.5)
    else:
        s.rect(bx, mid - 38, BW, 70, None, "line2", r=12, sw=2.5, dash=True)
    for c in range(3):
        cellc(s, bx + BW / 2 - 22 + c * 22, mid - 18, hexc, r=9)
    s.text(bx + BW / 2, mid + 18, lab, "s", "middle", "ink")
bx_end = BX0 + 3 * BW + 2 * BG
s.arrow(bx_end + 4, mid - 8, CX - 28, mid - 8, c="ink2", sw=2, head=7)
count(CX, mid - 8, "3", "clone 數")
s.arrow(CX + 28, mid - 8, SX - 28, mid - 8, c="ink2", sw=2, head=7)
s.text((CX + SX) / 2, mid - 24, "減 1", "s", "middle", "ink2")
subc(SX, mid - 8, "2")

# Morita 2020 lane ------------------------------------------------------------------------------------------------
y0, y1 = LANES[1]
s.text(16, y0 + 26, "Morita 2020・AML（123 位病人，每個樣本中位數 6,102 顆細胞）", "b", "start", "ink")
mid = (y0 + y1) / 2 + 8
tissue(cx("tum"), mid - 8, "1 個樣本")
f = scfile(cx("seq"), mid - 8, None)   # user 2026-12-07: no gene count under Morita
s.arrow(cx("tum") + 60, mid - 8, f[0] - 4, mid - 8, c="ink2", sw=2, head=7)
mx1 = matrix(MX0, mid - 70, [(1, 1, 1, 0), (1, 1, 0, 1), (1, 1, 1, 0), (1, 1, 0, 1), (1, 1, 1, 0)],
             ["SNV1", "SNV2", "SNV3", "SNV4"])
s.arrow(f[0] + f[2] + 2, mid - 8, MX0 - 4, mid - 8, c="ink2", sw=2, head=7)
s.text((MX0 + mx1) / 2, mid + 82, "每顆細胞 × 每個突變", "s", "middle", "ink2")
cp = chip(COL["rec"][0] + 30, mid - 23, "SCITE", "rec", w=100)
s.arrow(mx1 + 2, mid - 8, cp[0] - 4, mid - 8, c="c5", sw=2.5, head=8)
# mutation tree (user 2026-12-07: M1, M2 merged into the two leaves): root -> {SNV1 SNV2 SNV3, SNV1 SNV2 SNV4}; leaves = clones
P = {"root": (690, mid - 8), "L1": (820, mid - 46), "L2": (820, mid + 30)}
s.arrow(cp[0] + cp[2] + 2, mid - 8, P["root"][0] - 22, mid - 8, c="ink2", sw=2, head=7)
for b in ("L1", "L2"):
    s.line(*P["root"], P[b][0] - 88, P[b][1], "line2", 3)
s.circle(*P["root"], 18, "panel3", "ink2", 2)
s.text(P["root"][0], P["root"][1] + 6, "根", "s", "middle", "ink")
for nm, lab, col in (("L1", "SNV1 SNV2 SNV3", "c2"), ("L2", "SNV1 SNV2 SNV4", "c3")):
    x, y = P[nm]
    s.rect(x - 88, y - 17, 176, 34, "on", col, r=17, sw=3)
    s.text(x, y + 6, lab, "s", "middle", "ink")
s.text(820, mid + 72, "末端＝clone", "s", "middle", "ink2")
s.arrow(P["L1"][0] + 92, mid - 8, CX - 28, mid - 8, c="ink2", sw=2, head=7)
count(CX, mid - 8, "2", "末端數")
s.arrow(CX + 28, mid - 8, SX - 28, mid - 8, c="ink2", sw=2, head=7)
s.text((CX + SX) / 2, mid - 24, "減 1", "s", "middle", "ink2")
subc(SX, mid - 8, "1")

TITLE = "單細胞：Miles 直接數突變組合，Morita 從突變樹數末端"
NOTES = ("這頁和前兩頁同一種畫法，看兩組單細胞資料。兩組都用 Tapestri，一顆一顆細胞分開定序，只看 panel 上的幾個基因；表格一列是一顆細胞，紅色格子代表這顆細胞帶這個突變。"
         "上面是 Miles，骨髓疾病：突變組合相同的細胞算成同一個 clone，het 和 hom 分開算，至少要有 10 顆細胞才算數。clone 數減 1 就是 subclone 數，例子是 3 減 1 等於 2。"
         "下面是 Morita，AML：先用 SCITE 把突變排成一棵樹，再數樹的末端，末端數就是 clone 數，減 1 是 subclone 數，例子是 2 減 1 等於 1。"
         "要注意，如果排出來是直線樹，只有一個末端，subclone 數就是 0，所有突變都算主幹。突變名稱和數字都是舉例。")

write_page("sub-sc", page("sub-sc", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
