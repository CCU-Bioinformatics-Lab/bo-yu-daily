"""12-09 deck page 6 (sub-wgs): Liu 2020 and PCAWG as a paper-style workflow figure.

User 2026-12-06: 只要視覺化病人腫瘤資料輸入，snv 突變偵測工具，重建軟體，並在這些工具之間畫線，示意都刪除；
腫瘤類別寫上去，不用寫數量；流程太文字方塊，重畫成更像正式論文介紹工具時的示意圖。
Stage header row (tumour sample | sequencing | SNV detection | reconstruction | output), two lanes below.
Liu 2020 (Methods): SomaticSniper | MuTect x PhyloWGS | PyClone | DPClust | sciClone, every SNV tool feeds every
  reconstruction tool, each combination gives its own tree (CN tools TITAN | Battenberg not drawn; said in notes).
PCAWG: SNV tools from consensus MAF column i_Callers (broad, dkfz, muse, sanger; >= 2 callers per SNV,
  checked 2026-12-06) -> consensus SNV -> 11 methods (Dentro 2021) -> consensus -> one tree.
Icons (ICONS.md): cells, file, tree nodes, flow arrows.
"""
from slidekit import S, page, write_page, docfile, lib, SIZES, MIX, cellc

W, H = 1200, 566
s = S("sub-wgs", W, H)

COL = {"tum": (16, 140), "seq": (160, 250), "snv": (272, 500), "rec": (528, 892), "out": (908, 1184)}
HEAD = [("tum", "腫瘤樣本"), ("seq", "定序"), ("snv", "SNV 偵測"), ("rec", "演化樹重建"), ("out", "輸出")]
STAGE_C = {"tum": "c6", "seq": "ink2", "snv": "mut", "rec": "c5", "out": "c4"}
LANES = [(56, 286), (300, 562)]


def cx(k):
    return sum(COL[k]) / 2


def chip(x, y, text, stage, w=None, h=30):
    w = w or lib.width(text, SIZES["s"]) + 22
    s.rect(x, y, w, h, STAGE_C[stage], None, r=h / 2, op=0.16)
    s.rect(x, y, 5, h, STAGE_C[stage], None, r=2)
    s.text(x + w / 2 + 2, y + h / 2 + 6.5, text, "s", "middle", "ink")
    return (x, y, w, h)


def rgt(b):
    return b[0] + b[2], b[1] + b[3] / 2


def lft(b):
    return b[0], b[1] + b[3] / 2


def tissue(x, y, label):
    """Tumour piece: a soft blob with mixed cells (ICONS 細胞)."""
    s.raw(f'<ellipse cx="{x}" cy="{y}" rx="58" ry="44" fill="#F6E3EA" stroke="#C2497A" stroke-width="2"/>')
    pts = [(-30, -16), (-6, -22), (18, -16), (36, 2), (-38, 8), (-14, 2), (10, 6), (-22, 26), (4, 28), (26, 22)]
    for i, (dx, dy) in enumerate(pts):
        cellc(s, x + dx, y + dy, MIX[i % len(MIX)], r=10)
    s.text(x, y + 70, label, "s", "middle", "ink2")


def vcf(x, y):
    """Small file icon (ICONS 檔案) labelled VCF; (x, y) = left middle. Returns its box."""
    docfile(s, x, y - 27, w=48, h=54)
    s.text(x + 24, y + 9, "VCF", "s", "middle", "ink")
    return (x, y - 27, 48, 54)


def seqfile(x, y):
    docfile(s, x - 32, y - 42, w=64, h=84)
    s.text(x, y + 6, "WGS", "s", "middle", "ink2")
    return (x - 32, y - 42, 64, 84)


def tree(x, y, shape, sc=1.0):
    """Mini clone tree (ICONS 演化樹): root grey, subclones colored. shape: list of (parent, dx, dy, color)."""
    pos = {0: (x, y)}
    for i, (par, dx, dy, col) in enumerate(shape, start=1):
        px, py = pos[par]
        pos[i] = (px + dx * sc, py + dy * sc)
        s.line(px, py, *pos[i], "line2", 2.5)
    s.circle(x, y, 9 * sc, "panel3", "ink2", 2)
    for i, (_, _, _, col) in enumerate(shape, start=1):
        s.circle(*pos[i], 8 * sc, col, "ink2", 1.5)


def subc(x, y, n, r=26, label=True):
    """Unified end point of every lane: the subclone count (clone groups minus the clonal root)."""
    s.circle(x, y, r, "on", "ink", 3)
    s.text(x, y + (8 if r >= 20 else 6.5), n, "big" if r >= 20 else "b", "middle", "ink")
    if label:
        s.text(x, y + 54, "subclone 數", "s", "middle", "ink")


def merge(x, y, text):
    s.circle(x, y, 16, "hl", "ink2", 2.5)
    s.text(x, y - 26, text, "s", "middle", "ink2")
    return (x - 16, y - 16, 32, 32)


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

# Liu 2020 lane ---------------------------------------------------------------------------------------------------
y0, y1 = LANES[0]
s.text(16, y0 + 26, "Liu 2020・前列腺癌", "b", "start", "ink")
mid = (y0 + y1) / 2 + 12
tissue(cx("tum"), mid - 8, "1 個樣本")
f = seqfile(cx("seq"), mid)
s.arrow(cx("tum") + 60, mid - 8, f[0] - 4, mid - 8, c="ink2", sw=2, head=7)
snv = [chip(COL["snv"][0] + 14, mid - 52, "SomaticSniper", "snv", w=160),
       chip(COL["snv"][0] + 14, mid + 22, "MuTect", "snv", w=160)]
vcfs = []
for b in snv:
    v = vcf(b[0] + b[2] + 22, b[1] + b[3] / 2)
    s.line(*rgt(b), *lft(v), "ink2", 2)
    vcfs.append(v)
for b in snv:
    s.line(*rgt(f), *lft(b), "ink2", 2)
rec = [chip(COL["rec"][0] + 70, y0 + 44 + i * 46, n, "rec", w=150) for i, n in enumerate(["PhyloWGS", "PyClone", "DPClust", "sciClone"])]
for b, col in zip(vcfs, ["mut", "c3"]):
    for r in rec:
        s.line(*rgt(b), *lft(r), col, 2, op=0.75)
SHAPES = [[(0, -22, 30, "c1"), (0, 22, 30, "c2")],
          [(0, 0, 30, "c1"), (1, 0, 30, "c2")],
          [(0, -24, 28, "c1"), (0, 24, 28, "c2"), (1, 0, 30, "c3")],
          [(0, 0, 34, "c1")]]
tx = [COL["out"][0] + 76, COL["out"][0] + 140, COL["out"][0] + 204, COL["out"][0] + 262]
BX = COL["out"][0] + 16
s.line(BX, rec[0][1] + 15, BX, rec[-1][1] + 15, "ink2", 2.5)
for r in rec:
    s.line(*rgt(r), BX, r[1] + 15, "line2", 2)
s.arrow(BX, (rec[0][1] + rec[-1][1]) / 2 + 15, BX + 26, (rec[0][1] + rec[-1][1]) / 2 + 15, c="ink2", sw=2, head=7)
for x, sh in zip(tx, SHAPES):
    tree(x, y0 + 72, sh, sc=1.15)
for x, sh in zip(tx, SHAPES):
    subc(x, y1 - 66, str(len(sh)), r=15, label=False)
s.text(sum(COL["out"]) / 2, y1 - 22, "每種組合各 1 個 subclone 數", "s", "middle", "ink")

# PCAWG lane ------------------------------------------------------------------------------------------------------
y0, y1 = LANES[1]
s.text(16, y0 + 26, "PCAWG・泛癌（38 種癌別）", "b", "start", "ink")
mid = (y0 + y1) / 2 + 4
tissue(cx("tum"), mid - 8, "1 個樣本")
f = seqfile(cx("seq"), mid)
s.arrow(cx("tum") + 60, mid - 8, f[0] - 4, mid - 8, c="ink2", sw=2, head=7)
callers = [chip(COL["snv"][0] + 4, mid - 86 + i * 44, n, "snv", w=100) for i, n in enumerate(["Broad", "DKFZ", "MuSE", "Sanger"])]
for b in callers:
    s.line(*rgt(f), *lft(b), "ink2", 2)
# vote table: rows = SNV tools (the chips), columns = SNVs; a check = this tool found this SNV
VOTES = [[1, 1, 0, 1], [1, 1, 0, 0], [1, 0, 1, 0], [1, 1, 0, 1]]   # [tool][snv]
GX0, CS = callers[0][0] + callers[0][2] + 12, 26
for j in range(4):
    x = GX0 + j * CS + CS / 2
    n = sum(VOTES[i][j] for i in range(4))
    keep = n >= 2
    s.star(x, callers[0][1] - 16, 9, "mut")
    for i, b in enumerate(callers):
        y = b[1] + b[3] / 2
        s.rect(x - 11, y - 11, 22, 22, "on", "line2", r=4, sw=1.5)
        if VOTES[i][j]:
            s.path(f"M{x - 6:.1f} {y:.1f} L{x - 1.5:.1f} {y + 5:.1f} L{x + 7:.1f} {y - 6:.1f}", "c4", 3)
    s.text(x, callers[-1][1] + callers[-1][3] + 24, str(n), "b", "middle", "c4" if keep else "mut")
    if not keep:
        s.xmark(x, callers[0][1] - 16, 11, "mut", 3)
s.text(GX0 - 8, callers[-1][1] + callers[-1][3] + 24, "票數", "s", "end", "ink2")
gx1 = GX0 + 4 * CS
v1 = vcf(gx1 + 14, mid - 20)
s.arrow(gx1 + 2, mid - 20, v1[0] - 2, mid - 20, c="ink2", sw=2, head=6)

# 11 reconstruction tools, each with its number of clusters (badge); drop the outlier, take the median count.
# Counts are an illustration of the rule (Dentro 2021 WeMe: remove outlier clusterings, K = ceiling of the
# median number of clusters of the rest); not real data.
methods = ["BayClone-C", "Ccube", "CliP", "cloneHD", "CTPsingle", "DPClust",
           "PhylogicNDT", "PhyloWGS", "PyClone", "Sclust", "SVclone"]
COUNTS = [3, 3, 2, 3, 4, 3, 3, 2, 3, 3, 6]
OUTLIER = 10
GX, GY = v1[0] + v1[2] + 32, y0 + 16
for i, (n, k) in enumerate(zip(methods, COUNTS)):
    c, r = divmod(i, 6)
    x, y, w, h = GX + c * 160, GY + r * 37, 148, 29
    out = i == OUTLIER
    s.rect(x, y, w, h, "c5", None, r=h / 2, op=0.07 if out else 0.16)
    s.rect(x, y, 5, h, "c5", None, r=2)
    s.text(x + (w - 30) / 2 + 3, y + h / 2 + 6.5, n, "s", "middle", "ink2" if out else "ink")
    s.circle(x + w - 15, y + h / 2, 12, "on", "mut" if out else "c5", 2)
    s.text(x + w - 15, y + h / 2 + 6.5, str(k), "b", "middle", "mut" if out else "ink")
    if out:
        s.line(x + 6, y + h / 2, x + w + 2, y + h / 2, "mut", 2.5)
FR = (GX - 10, GY - 8, 2 * 160 + 8, 6 * 37 + 8)
s.rect(*FR, None, "c5", r=12, sw=2, dash=True)
s.arrow(*rgt(v1), FR[0] - 2, mid - 20, c="c5", sw=2.5, head=8)
MX = COL["out"][0] + 56
s.line(FR[0] + FR[2], mid - 20, MX - 22, mid - 20, "c5", 2.5)
s.circle(MX, mid - 20, 22, "hl", "ink2", 2.5)
s.text(MX, mid - 12, "3", "big", "middle", "ink")
s.text(MX, mid - 52, "群數中位數", "s", "middle", "ink2")
SX = COL["out"][0] + 232
s.arrow(MX + 24, mid - 20, SX - 28, mid - 20, c="ink2", sw=2, head=7)
s.text((MX + SX) / 2 + 10, mid - 32, "扣掉根", "s", "middle", "ink2")
subc(SX, mid - 20, "2")
s.text(16, y1 - 14, "胰臟癌、肝癌、前列腺癌 …", "s", "start", "ink2")

TITLE = "WGS 單一樣本：Liu 2020 每種組合各出一棵樹，PCAWG 多個工具合成一棵樹"
NOTES = ("這頁用論文常見的流程圖，看兩組 WGS 資料怎麼接工具。上面是 Liu 2020，前列腺癌，每人一個樣本。"
         "兩種 SNV 偵測工具，每一種都接到四種重建軟體，每個組合各出一棵樹，扣掉根以外的節點數就是那條流程的 subclone 數，所以同一個腫瘤有 16 個答案；圖上沒畫的 CN 工具也有兩種，所以全部是 16 條流程。"
         "下面是 PCAWG，很多癌別混在一起。第一次合併是投票：每個 SNV 看四個工具有幾個找到，打勾的格子就是找到，兩票以上才留下，只有一票的打叉丟掉。"
         "留下的 SNV 交給 11 個重建軟體各自分群，每個軟體右邊的數字是它分出幾群。"
         "差最多的那個先劃掉，剩下的群數取中位數，這裡是 3 群，扣掉代表主幹的那一群，就是 2 個 subclone；這些數字是舉例。")

write_page("sub-wgs", page("sub-wgs", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
