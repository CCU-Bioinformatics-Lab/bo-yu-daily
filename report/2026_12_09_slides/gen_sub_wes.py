"""12-09 deck page 7 (sub-wes): TCGA (Raynaud 2018) and TRACERx421 (Frankell 2023), in the page-6 workflow style.

User 2026-12-06: 把每一組資料集的 subclone 分析過程製作到報告中，圖片說明就好；第七頁按照第六頁風格重新設計。
Stage header row (tumour sample | sequencing | SNV detection | reconstruction | output), two lanes.
TCGA (Raynaud 2018 fulltext): mutation MAF files downloaded from FireHose / cBioPortal (authors did not call SNVs);
  PhyloWGS; the 50 highest-likelihood trees, clone number = likelihood-weighted mean (non-integer).
TRACERx421 (Frankell 2023 Methods, verbatim check 2026-12-06): VarScan2 + MuTect per region; kept if called by
  both (VAF > 2%) or by VarScan2 only with VAF >= 5%; depth >= 30, >= 10 supporting reads. CONIPHER groups SNVs by
  the regions where they are seen (>= 1 mutant read), clusters each group, builds one tree.
Numbers in the output (2.4 clones), grid patterns and tree shapes are illustrations (said in the notes).
"""
from slidekit import S, page, write_page, docfile, lib, SIZES, MIX, cellc

W, H = 1200, 566
s = S("sub-wes", W, H)

COL = {"tum": (16, 140), "seq": (160, 250), "snv": (272, 500), "rec": (528, 892), "out": (908, 1184)}
HEAD = [("tum", "腫瘤樣本"), ("seq", "定序"), ("snv", "SNV 偵測"), ("rec", "演化樹重建"), ("out", "輸出")]
STAGE_C = {"tum": "c6", "seq": "ink2", "snv": "mut", "rec": "c5", "out": "c4"}
LANES = [(56, 286), (300, 562)]
PAT = {"all": "ink2", "a": "c2", "b": "c3"}       # presence patterns in TRACERx (all regions / R1+R2 / R3+R4)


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


def tissue(x, y, label, regions=False):
    """Tumour piece: a soft blob with mixed cells (ICONS 細胞); regions=True draws 4 sampled pieces R1-R4."""
    s.raw(f'<ellipse cx="{x}" cy="{y}" rx="58" ry="44" fill="#F6E3EA" stroke="#C2497A" stroke-width="2"/>')
    pts = [(-30, -16), (-6, -22), (18, -16), (36, 2), (-38, 8), (-14, 2), (10, 6), (-22, 26), (4, 28), (26, 22)]
    for i, (dx, dy) in enumerate(pts):
        cellc(s, x + dx, y + dy, MIX[i % len(MIX)], r=10)
    if regions:
        for i, (dx, dy) in enumerate([(-30, -18), (24, -18), (-30, 18), (24, 18)]):
            s.rect(x + dx - 20, y + dy - 15, 40, 30, None, "ink", r=6, sw=2, dash=True)
    s.text(x, y + 70, label, "s", "middle", "ink2")


def wes(x, y, text="WES", w=64, h=84):
    docfile(s, x - w / 2, y - h / 2, w=w, h=h)
    s.text(x, y + 6, text, "s", "middle", "ink2")
    return (x - w / 2, y - h / 2, w, h)


def vcf(x, y, text="VCF"):
    docfile(s, x, y - 27, w=48, h=54)
    s.text(x + 24, y + 9, text, "s", "middle", "ink")
    return (x, y - 27, 48, 54)


def tree(x, y, shape, sc=1.0, cols=None):
    pos = {0: (x, y)}
    for i, (par, dx, dy, col) in enumerate(shape, start=1):
        px, py = pos[par]
        pos[i] = (px + dx * sc, py + dy * sc)
        s.line(px, py, *pos[i], "line2", 2.5)
    s.circle(x, y, 9 * sc, "panel3", "ink2", 2)
    for i, (_, _, _, col) in enumerate(shape, start=1):
        s.circle(*pos[i], 8 * sc, col, "ink2", 1.5)


def subc(x, y, n):
    """Unified end point of every lane: the subclone count (clone groups minus the clonal root)."""
    s.circle(x, y, 26, "on", "ink", 3)
    s.text(x, y + 8, n, "big", "middle", "ink")
    s.text(x, y + 54, "subclone 數", "s", "middle", "ink")


def card(x, y, shape):
    s.rect(x - 34, y - 14, 68, 74, "on", "line2", r=8, sw=1.8)
    tree(x, y, shape, sc=0.8)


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

# TCGA lane -------------------------------------------------------------------------------------------------------
y0, y1 = LANES[0]
s.text(16, y0 + 26, "TCGA（Raynaud 2018）・泛癌：32 種癌別，有乳癌、黑色素瘤、肺腺癌等", "b", "start", "ink")
mid = (y0 + y1) / 2 + 12
tissue(cx("tum"), mid - 8, "1 個樣本")
f = wes(cx("seq"), mid)
s.arrow(cx("tum") + 60, mid - 8, f[0] - 4, mid - 8, c="ink2", sw=2, head=7)
maf = vcf(COL["snv"][0] + 70, mid, "MAF")
s.text(maf[0] + 24, mid + 52, "TCGA 公開突變檔", "s", "middle", "ink2")
s.line(*rgt(f), *lft(maf), "ink2", 2, dash=True)
pw = chip(COL["rec"][0] + 6, mid - 15, "PhyloWGS", "rec", w=130)
s.arrow(*rgt(maf), pw[0] - 2, mid, c="ink2", sw=2, head=7)
SH = [[(0, -20, 28, "c1"), (0, 20, 28, "c2")], [(0, 0, 28, "c1"), (1, 0, 26, "c2")], [(0, -20, 28, "c1"), (0, 20, 28, "c2"), (1, 0, 26, "c3")]]
CX0 = pw[0] + pw[2] + 64
for i, sh in enumerate(SH):
    card(CX0 + i * 70, mid - 30, sh)
s.text(CX0 + 70, mid + 70, "likelihood 最高的 50 棵", "s", "middle", "ink2")
s.line(*rgt(pw), CX0 - 38, mid, "ink2", 2)
MX, RX, SX = COL["out"][0] + 40, COL["out"][0] + 136, COL["out"][0] + 232
s.arrow(CX0 + 2 * 70 + 38, mid - 8, MX - 28, mid - 8, c="ink2", sw=2, head=7)
s.circle(MX, mid - 8, 26, "hl", "ink2", 2.5)
s.text(MX, mid, "2.4", "big", "middle", "ink")
s.text(MX, mid + 46, "加權平均", "s", "middle", "ink2")
s.arrow(MX + 28, mid - 8, RX - 28, mid - 8, c="ink2", sw=2, head=7)
s.text((MX + RX) / 2, mid - 44, "四捨五入", "s", "middle", "ink2")
s.circle(RX, mid - 8, 26, "panel3", "ink2", 2.5)
s.text(RX, mid, "2", "big", "middle", "ink")
s.text(RX, mid + 46, "群數", "s", "middle", "ink2")
s.arrow(RX + 28, mid - 8, SX - 28, mid - 8, c="ink2", sw=2, head=7)
s.text((RX + SX) / 2, mid - 44, "扣掉根", "s", "middle", "ink2")
subc(SX, mid - 8, "1")

# TRACERx lane ----------------------------------------------------------------------------------------------------
y0, y1 = LANES[1]
s.text(16, y0 + 26, "TRACERx421・非小細胞肺癌", "b", "start", "ink")
mid = (y0 + y1) / 2 + 4
tissue(cx("tum"), mid - 8, "一個腫瘤切", regions=True)
s.text(cx("tum"), mid - 8 + 92, "2–11 個區域", "s", "middle", "ink2")
files = []
for i in range(4):
    fx, fy = cx("seq") - 30 + i * 8, mid - 70 + i * 26
    files.append((fx, fy))
for i, (fx, fy) in enumerate(files):
    docfile(s, fx, fy, w=50, h=62)
    s.text(fx + 25, fy + 40, "WES" if i == 3 else "", "s", "middle", "ink2")
s.arrow(cx("tum") + 60, mid - 8, files[0][0] - 4, mid - 8, c="ink2", sw=2, head=7)
fr = (files[-1][0] + 50, mid)
callers = [chip(COL["snv"][0] + 26, mid - 62, "VarScan2", "snv", w=130), chip(COL["snv"][0] + 26, mid + 2, "MuTect", "snv", w=130)]
for b in callers:
    s.line(fr[0], fr[1] - 8, *lft(b), "ink2", 2)
v = vcf(COL["snv"][1] - 56, mid - 16, "VCF")
s.text(v[0] + 30, mid + 40, "每區 1 份", "s", "middle", "ink2")
for b in callers:
    s.line(*rgt(b), *lft(v), "mut", 2, op=0.75)

# CONIPHER: presence grid (SNV x region) -> groups by pattern -> one tree
GX, GY, CS = COL["rec"][0] + 40, y0 + 52, 26
ROWS = [("all", [1, 1, 1, 1]), ("all", [1, 1, 1, 1]), ("a", [1, 1, 0, 0]), ("a", [1, 1, 0, 0]), ("b", [0, 0, 1, 1])]
for j in range(4):
    s.text(GX + j * CS + CS / 2, GY - 8, f"R{j + 1}", "s", "middle", "ink2")
for i, (pat, row) in enumerate(ROWS):
    yy = GY + i * CS
    s.star(GX - 16, yy + CS / 2, 8, "mut")
    for j, on in enumerate(row):
        s.rect(GX + j * CS + 2, yy + 2, CS - 4, CS - 4, PAT[pat] if on else "on", "line2", r=3, sw=1.2)
s.arrow(*rgt(v), GX - 30, mid - 16, c="c5", sw=2.5, head=8)
cp = chip(GX + 4 * CS + 30, mid - 31, "CONIPHER", "rec", w=130)
s.arrow(GX + 4 * CS + 6, mid - 16, cp[0] - 2, mid - 16, c="c5", sw=2.5, head=7)
s.text(GX + 2 * CS, GY + 5 * CS + 30, "依出現的區域分組", "s", "middle", "ink2")
TX = COL["out"][0] + 90
s.arrow(*rgt(cp), COL["out"][0] + 12, mid - 16, c="ink2", sw=2, head=7)
tree(TX, mid - 62, [(0, -34, 40, PAT["a"]), (0, 34, 40, PAT["b"]), (1, -18, 36, "c1"), (1, 18, 36, "c5")], sc=1.15)
s.text(TX, y1 - 20, "所有區域一起建 1 棵樹", "s", "middle", "ink2")
s.arrow(TX + 58, mid - 16, SX - 28, mid - 16, c="ink2", sw=2, head=7)
s.text(TX + 82, mid - 32, "扣掉根", "s", "middle", "ink2")
subc(SX, mid - 16, "4")

TITLE = "WES：TCGA 取 50 棵樹的平均群數，TRACERx 把多個區域放在一起建樹"
NOTES = ("這頁和上一頁同一種畫法，看兩組 WES 資料。上面是 TCGA，很多癌別，每人一個樣本。"
         "作者沒有自己找 SNV，是直接下載 TCGA 公開的突變檔，交給 PhyloWGS 建樹；取可能性最高的 50 棵，依可能性加權平均群數，所以不是整數；我們再分析時四捨五入成整數，例如 2.4 算 2 群，再扣掉代表主幹的根，就是 1 個 subclone；這些數字是舉例。"
         "下面是 TRACERx，肺癌，每個腫瘤切 2 到 11 個區域，每區各自定序，兩個工具都找到的 SNV 留下，只有 VarScan2 找到的要頻率夠高才留。"
         "再看每個 SNV 在哪幾區出現，出現的區域相同就分成一組，CONIPHER 把所有區域放在一起建一棵樹，扣掉根以外的節點數就是 subclone 數，這裡是 4 個。")

write_page("sub-wes", page("sub-wes", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
