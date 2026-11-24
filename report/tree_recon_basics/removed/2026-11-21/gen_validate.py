"""Page 10 (validate): candidate data besides HG008 to check whether the fixed-parameter HP simulation tree is close
to real tumour evolution. Options only (CLAUDE.md M1; 11-18 P4: the user picks the simulator-validation route).

Two layers to check (sim_validation_methods_2026-11-18 summary): evolution layer (tree shape, clone count, clone
shares, branch lengths) and HP layer (SNVs split ~50/50, descendants keep the ancestor's HP).
Candidates (repo sources):
  A HGSOC single-nucleus truth trees (R01 McPherson 2016; local copy listed in docs/tumor_sample.md:150-178)
    single-cell exception to the long-read rule (CLAUDE.md); clusters defined from bulk (R01 summary.md:142)
  B lung cancer long-read bulk (B04 Sakamoto 2022, B10 Haga 2023): SNVs assigned to HP (>=3 mutant reads on one HP),
    PyClone-VI clones; raw data controlled at JGA (B04 summary.md:52; B10 fulltext.md:185)
  C mouse melanoma 23 single-cell-derived sublines, ONT (B01): long-read tree (ScisTree); inbred strain, no germline
    heterozygosity -> no germline phasing (B01 summary.md:21)
Excluded: short-read bulk statistics (TRACERx, PCAWG; long-read-only rule), normal-tissue postzygotic data (O3),
  COLO829 (closed 11-06), HCC1395 (paused 11-04).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 600
s = S("validate", W, H)


def check(x, y, ok=True):
    if ok:
        s.path(f"M{x - 9} {y - 6} l6 7 l12 -15", "c4", 3.5)
    else:
        s.xmark(x, y - 6, 8, "mut", 3)


# top: two layers ---------------------------------------------------------------------------------
s.rect(0, 0, W, 92, "panel", r=12)
s.text(24, 38, "要驗證的兩層", "h", "start", "ink")
s.rect(200, 14, 440, 64, "on", "c4", r=10, sw=2)
s.text(220, 40, "演化層", "b", "start", "c4")
s.text(220, 66, "樹形、clone 數、clone 比例、枝長", "s", "start", "ink")
s.rect(660, 14, 360, 64, "on", "hp1", r=10, sw=2)
s.text(680, 40, "HP 層", "b", "start", "hp1")
s.text(680, 66, "SNV 各半、後代沿用祖先的 HP", "s", "start", "ink")
s.text(W - 20, 40, "HG008 以外", "s", "end", "ink2")

# candidate cards --------------------------------------------------------------------------------
CW, GAP, Y = 384, 24, 110
cards = [
    ("A", "卵巢癌單核定序樹", "HGSOC，3 位病人", "single", True, False,
     ["本機已有（PhyClone 的真值）", "clone 定義來自 bulk，", "不是完全獨立"]),
    ("B", "肺癌 long read bulk", "SNV 已分到 HP，有 clone", "longread", False, True,
     ["樹是軟體推出來的", "原始資料要向 JGA 申請", ""]),
    ("C", "小鼠黑色素瘤 23 株", "long read，單細胞衍生株", "lines", True, False,
     ["近交系小鼠兩條染色體幾乎相同，", "分不出 HP", "細胞株、非人類"]),
]
for i, (lab, name, sub, icon, evo, hp, risks) in enumerate(cards):
    x = i * (CW + GAP)
    s.rect(x, Y, CW, 380, "panel", r=12)
    s.circle(x + 26, Y + 30, 16, "ink")
    s.text(x + 26, Y + 37, lab, "b", "middle", "on")
    s.text(x + 52, Y + 38, name, "h", "start", "ink")
    s.text(x + 52, Y + 66, sub, "s", "start", "ink2")
    # icon
    ix, iy = x + CW / 2, Y + 128
    if icon == "single":
        for k in range(7):
            s.cell(ix - 90 + k * 30, iy - 12, 11, ["c1", "c1", "c2", "c2", "c2", "c3", "c3"][k])
        s.arrow(ix, iy + 6, ix, iy + 30, c="ink2", sw=2.5)
        s.line(ix, iy + 36, ix, iy + 52, "line2", 3)
        s.line(ix, iy + 52, ix - 26, iy + 72, "line2", 3)
        s.line(ix, iy + 52, ix + 26, iy + 72, "line2", 3)
        for p, c in [((ix, iy + 52), "c1"), ((ix - 26, iy + 72), "c2"), ((ix + 26, iy + 72), "c3")]:
            s.circle(*p, 8, c, "cellline", 1.2)
    elif icon == "longread":
        for j, (col, star) in enumerate([("hp1", True), ("hp1", True), ("hp2", False), ("hp2", False)]):
            y = iy - 20 + j * 20
            s.bar(ix - 110 + (j % 2) * 30, y, 190, col, h=10)
            if star:
                s.star(ix - 10 + (j % 2) * 30, y, 7)
        s.text(ix + 120, iy - 14, "HP1", "s", "start", "hp1")
        s.text(ix + 120, iy + 26, "HP2", "s", "start", "hp2")
    else:
        for k in range(6):
            cx = ix - 100 + k * 40
            s.circle(cx, iy - 8, 13, "c1" if k < 3 else "c2", "cellline", 1.2)
            s.line(cx, iy + 6, cx, iy + 28, "line2", 2)
        s.line(ix - 100, iy + 28, ix + 100, iy + 28, "line2", 2)
        s.line(ix, iy + 28, ix, iy + 50, "line2", 2)
        s.text(ix, iy + 72, "每株各自 ONT 定序", "s", "middle", "ink2")
    # what it can check
    yy = Y + 250
    check(x + 34, yy, evo)
    s.text(x + 52, yy, "演化層", "t", "start", "c4" if evo else "mut")
    check(x + 214, yy, hp)
    s.text(x + 232, yy, "HP 層", "t", "start", "c4" if hp else "mut")
    for j, r in enumerate(risks):
        s.text(x + 24, Y + 296 + j * 26, r, "s", "start", "ink")

# excluded ---------------------------------------------------------------------------------------
s.rect(0, H - 92, W, 92, "panel2", r=12)
s.text(24, H - 56, "不採用", "b", "start", "mut")
ex = [("short read bulk 統計（TRACERx、PCAWG）", "規定只用 long read"),
      ("正常組織的突變", "不能回答腫瘤"),
      ("COLO829、HCC1395", "已結案／暫停")]
for j, (a, b) in enumerate(ex):
    x = [120, 560, 860][j]
    s.xmark(x, H - 62, 8, "mut", 3)
    s.text(x + 16, H - 56, a, "s", "start", "ink")
    s.text(x + 16, H - 28, b, "s", "start", "ink2")
tag(s, W - 136, 70, "候選，待選", "infer")

TITLE = "HP 模擬樹像不像真實腫瘤：HG008 以外的三個候選驗證資料"
NOTES = ("這頁要看的是：除了 HG008，還有哪些資料能檢查我們的 HP 模擬樹像不像真實腫瘤。這些是候選，還沒選。"
         "上面先分兩層：演化層看樹形、clone 數、clone 比例、枝長；HP 層看 SNV 是不是各半落在兩條 HP、後代是不是沿用祖先的 HP。"
         "A 是卵巢癌病人的單核定序樹，本機已經有，是 PhyClone 用的真值；能檢查演化層，但沒有 HP，而且 clone 的定義來自 bulk，不完全獨立。"
         "B 是肺癌的 long read bulk，論文已經把 SNV 分到 HP，也有 clone；能檢查 HP 層，但樹是軟體推出來的，原始資料要向 JGA 申請。"
         "C 是小鼠黑色素瘤 23 個單細胞衍生株，每株都用 long read 定序；能檢查演化層，但近交系小鼠的兩條染色體幾乎相同，分不出 HP。"
         "最下面是不採用的：short read 的 bulk 統計違反只用 long read 的規定；正常組織不能回答腫瘤；COLO829 已結案、HCC1395 暫停。")

write_page("validate", page("validate", TITLE, s, notes=NOTES))
