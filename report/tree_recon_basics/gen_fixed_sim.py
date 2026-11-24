"""Page 9 (fixed-sim): the current fixed-parameter simulation (diplosim = CONIPHER framework + HP) and one real tree.

Fixed parameters:
  batch defaults (user 2026-11-18) tools/run_diplosim_haploclone_batch.py:14,51-54: 3 tumour clones, 1000 SNVs,
    coverage 60, purity 1.0
  2026-11-22 comment "改40x": depth shown as 40x (HCC1395 ONT 1+1 median depth 40x; diplosim/DECISIONS.md 2026-11-22).
    Seed 6 truth tree/truth.tsv at coverage 40 are byte-identical to the 60x run (checked 2026-11-22), so the tree on
    the right is unchanged.
  diplosim defaults diplosim/src/params.rs:63-86: truncal SNV share 0.5, no CNA (gain/loss 0), no WGD,
    no mutation loss, prop_snv_on_b 0.5 (each SNV HP1 or HP2 with probability 1/2, independent)
  one sample (diplosim/DECISIONS.md 2026-10-29)
Tree = pure_tumor_baseline sim seed 6 (/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work/in6/truth*.tsv):
  clone 4 root->4 CCF 1.0, 500 SNVs (allele A 239, B 261)
  clone 5 4->5  CCF 0.80, 312 SNVs (A 157, B 155)
  clone 1 4->1  CCF 0.10, 188 SNVs (A 100, B 88)
  allele A = HP1, B = HP2. Slide renames clones 4/5/1 to clone 1/2/3.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 540
s = S("fixed-sim", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}

# left: fixed parameters ------------------------------------------------------------------------------
LW = 540
s.rect(0, 0, LW, H, "panel", r=12)
s.text(24, 40, "目前固定的參數", "h", "start", "ink")
rows = [
    ("腫瘤 clone 數", "3 個（含 main clone）", "固定"),
    ("SNV 數", "1,000 個", "固定"),
    ("main clone SNV 比例", "50%", "沿用"),
    ("定序深度", "40×", "固定"),
    ("purity", "1.0（純腫瘤）", "固定"),
    ("copy number", "全部 1+1，沒有變化", "修改"),
    ("樣本數", "1 個", "固定"),
    ("每個 SNV 的 HP", "隨機：HP1、HP2 各 50%", "新加"),
]
TAGC = {"固定": "ink2", "沿用": "c4", "修改": "stdis", "新加": "hp1"}
for j, (name, val, kind) in enumerate(rows):
    y = 92 + j * 54
    if kind == "新加":
        s.rect(14, y - 32, LW - 28, 48, "hl", r=8)
    s.text(30, y, name, "t", "start", "ink")
    s.text(LW - 104, y, val, "t", "end", "mut" if kind == "新加" else "ink")
    w = 64
    s.rect(LW - 88, y - 22, w, 30, None, TAGC[kind], r=15, sw=2)
    s.text(LW - 88 + w / 2, y, kind, "s", "middle", TAGC[kind])
s.text(30, H - 22, "沿用、修改、新加：和 CONIPHER 預設相比", "s", "start", "ink2")

# right: one real tree with HP split per edge ------------------------------------------------------------
RX = LW + 30
RW = W - RX
s.rect(RX, 0, RW, H, "panel", r=12)
s.text(RX + 24, 40, "模擬出的一棵樹（分支樹）", "h", "start", "ink")
tag(s, W - 196, 34, "實際結果：第 6 棵", "real")

cx = RX + RW / 2 - 40
root, n1 = (cx, 92), (cx, 210)
n2, n3 = (cx - 110, 380), (cx + 110, 380)
for a, b in [(root, n1), (n1, n2), (n1, n3)]:
    s.line(*a, *b, "line2", 4)
s.circle(*root, 14, "normal", "cellline", 1.5)
s.text(root[0] + 24, root[1] + 7, "正常細胞", "s", "start", "ink2")
for p, c, lab in [(n1, 1, "clone 1  CCF 1.0"), (n2, 2, "clone 2  CCF 0.80"), (n3, 3, "clone 3  CCF 0.10")]:
    s.circle(*p, 22, COL[c], "cellline", 1.5)
s.text(n1[0] + 32, n1[1] + 8, "clone 1  CCF 1.0", "t", "start", COL[1])
s.text(n2[0], n2[1] + 50, "clone 2", "t", "middle", COL[2])
s.text(n2[0], n2[1] + 76, "CCF 0.80", "t", "middle", COL[2])
s.text(n3[0], n3[1] + 50, "clone 3", "t", "middle", COL[3])
s.text(n3[0], n3[1] + 76, "CCF 0.10", "t", "middle", COL[3])


def hp_bar(x, y, h1, h2, anchor="start"):
    """Edge label: SNV count split into HP1 / HP2 as a two-colour bar."""
    tot = h1 + h2
    w = 150
    x0 = x if anchor == "start" else x - w
    s.text(x0, y - 14, f"{tot} 個 SNV", "s", "start", "mut")
    s.rect(x0, y - 4, w * h1 / tot, 16, "hp1", r=0)
    s.rect(x0 + w * h1 / tot, y - 4, w * h2 / tot, 16, "hp2", r=0)
    s.text(x0, y + 34, f"HP1 {h1}", "s", "start", "hp1")
    s.text(x0 + w, y + 34, f"HP2 {h2}", "s", "end", "hp2")


s.star(cx, 151, 10)
hp_bar(cx + 22, 150, 239, 261)
s.star((n1[0] + n2[0]) / 2, (n1[1] + n2[1]) / 2, 10)
hp_bar((n1[0] + n2[0]) / 2 - 44, 300, 157, 155, "end")
s.star((n1[0] + n3[0]) / 2, (n1[1] + n3[1]) / 2, 10)
hp_bar((n1[0] + n3[0]) / 2 + 44, 300, 100, 88)

TITLE = "固定參數模擬：CONIPHER 架構，加上每個 SNV 隨機落在 HP1 或 HP2"
NOTES = ("這頁要看的是目前實驗用的固定參數，以及用它模擬出的一棵樹。"
         "左邊是固定的參數：3 個腫瘤 clone，包含 main clone；1,000 個 SNV，main clone 放一半；定序深度 40×，對齊 HCC1395 真實資料的中位深度；purity 1.0，也就是純腫瘤；"
         "copy number 全部 1 加 1，沒有變化；只有 1 個樣本。標「沿用」的是 CONIPHER 原本的預設；copy number 標「修改」，因為 CONIPHER 預設會有 copy number 變化，我們先關掉；"
         "黃色這一列是新加的：每個 SNV 隨機落在 HP1 或 HP2，各一半，彼此獨立。"
         "右邊是實際模擬出的第 6 棵樹，是一棵分支樹。正常細胞先得到 500 個 SNV 變成 clone 1，"
         "再分出 CCF 0.80 的 clone 2，有 312 個 SNV，和 CCF 0.10 的 clone 3，有 188 個 SNV。"
         "每條枝上的色條是這些 SNV 落在 HP1 和 HP2 的個數，三條枝都接近各半。")

write_page("fixed-sim", page("fixed-sim", TITLE, s, notes=NOTES))
