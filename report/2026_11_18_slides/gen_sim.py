"""Simulation pages: p5 sim-method, p6 sim-result, p6b sim-shape, p7 sim-why (2026-11-18 deck, BRIEF rows 5-7).

p6 (11-15): one-factor-at-a-time grid, lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat/summary_c01-c10.txt (R7).

Numbers come from lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base/ (BRIEF R4): results.tsv for the
per-tree dots (mean of the two haploclone seeds, then 加 HP - 不加 HP), summary.txt for means and CIs,
truth_trees.txt for tree 7. The tree-7 split (0.42 group into the 0.49 and 0.34 groups) is the first trial
run, lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_first_run/ section 3. HG008 numbers: R5 README (63x ONT,
116x PacBio, 43.4% 1+1) and GIAB note (cell line, purity near 1, not measured).
"""
import csv
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from slidekit import S, page, write_page, tag
from lib import width
from gen_bg import dice, fraction, mark  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
R4 = ROOT / "lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base"


def tree_diffs():
    rows = list(csv.DictReader(open(R4 / "results.tsv"), delimiter="\t"))
    acc = {}
    for r in rows:
        acc.setdefault((int(r["sim_seed"]), r["mode"]), []).append(float(r["pair_acc"]))
    return [st.mean(acc[(t, "a1")]) - st.mean(acc[(t, "base")]) for t in range(1, 11)]


# ---- small pictograms ---------------------------------------------------------------

def node(s, x, y, col, r=12):
    s.circle(x, y, r, col, "cellline", 1.5)


def edge(s, a, b, sw=3):
    s.line(a[0], a[1], b[0], b[1], "ink2", sw)


def doc(s, x, y, w, h):
    """A file: a page with a folded corner."""
    f = 18
    s.path(f"M{x} {y} L{x + w - f} {y} L{x + w} {y + f} L{x + w} {y + h} L{x} {y + h} Z", "line2", 2, "on")
    s.path(f"M{x + w - f} {y} L{x + w - f} {y + f} L{x + w} {y + f}", "line2", 2)


def tree7(s, cx, top, dx=36, dy=42, r=10):
    """Tree 7 shape (root -> 0.42 -> 0.34; root -> 0.49 -> 0.08), small, no labels."""
    root, a, b = (cx, top), (cx - dx, top + dy), (cx + dx, top + dy)
    a2, b2 = (cx - dx, top + 2 * dy), (cx + dx, top + 2 * dy)
    for p, q in [(root, a), (root, b), (a, a2), (b, b2)]:
        edge(s, p, q, 2.5)
    node(s, *root, "ink", r)
    for p, c in [(a, "c1"), (b, "c2"), (a2, "c3"), (b2, "vessel")]:
        node(s, *p, c, r)


def tree_small(s, cx, top, cols, dx=26, dy=34, r=8):
    """Reconstructed-tree icon: root -> two children -> one grandchild on the left."""
    root, a, b, a2 = (cx, top), (cx - dx, top + dy), (cx + dx, top + dy), (cx - dx, top + 2 * dy)
    for p, q in [(root, a), (root, b), (a, a2)]:
        edge(s, p, q, 2)
    node(s, *root, "ink", r)
    for p, c in zip([a, b, a2], cols):
        node(s, *p, c, r)


def check(s, x, y, ok=True):
    s.text(x, y, "✓" if ok else "✗", "b", "start", "c4" if ok else "stdis")


# ---- p5 sim-method ----------------------------------------------------------------------

def p5():
    s = S("p5", 1200, 560)
    # the question (user 11-14: say what the simulator makes, then what we ask haploclone)
    s.rect(0, 0, 1200, 50, "hl", None, r=10)
    s.text(600, 33, "問題：全部 1+1、只有 SNV 時，加上 HP1／HP2，haploclone 能不能重建出一模一樣的樹？", "b", "middle")

    # frame A: diplosim makes data with a known answer (5 steps); frame B: haploclone (2 steps)
    fy, fh = 64, 236
    s.rect(0, fy, 772, fh, "panel", None, r=10)
    s.text(14, fy + 28, "diplosim：產生已知答案", "h")
    s.rect(788, fy, 412, fh, "panel", None, r=10)
    s.text(802, fy + 28, "haploclone：重建，再和真值比", "h")
    cw, gap, cy = 142, 10, fy + 44
    xs = [10 + i * (cw + gap) for i in range(5)]
    for i, x in enumerate(xs):
        s.rect(x, cy, cw, 182, "on", None, r=8)
        s.circle(x + 16, cy + 16, 11, "ink2")
        s.text(x + 16, cy + 22, str(i + 1), "s", "middle", "on")
    labels = [("隨機產生樹", "5 個 clone"), ("分支放 SNV", "共 1,000 個"), ("隨機選 HP", "HP1、HP2 各半"),
              ("全部 1+1", "兩條各一份"), ("產生計數", "ref／alt 分 HP")]
    for x, (t1, t2) in zip(xs, labels):
        s.text(x + cw / 2, cy + 146, t1, "b", "middle")
        s.text(x + cw / 2, cy + 172, t2, "s", "middle", "ink2")
    # 1 a random tree (tree 7 shape)
    tree7(s, xs[0] + 71, cy + 30, dx=34, dy=40, r=10)
    # 2 new SNVs on each branch
    tree7(s, xs[1] + 71, cy + 30, dx=34, dy=40, r=10)
    for sx, sy in [(-17, 50), (17, 50), (-34, 90), (34, 90)]:
        s.star(xs[1] + 71 + sx - 8, cy + sy - 2, 7)
    # 3 each SNV goes to HP1 or HP2, 50 % each, independently
    x = xs[2]
    dice(s, x + 72, cy + 4, 24)
    fraction(s, x + 118, cy + 20, "1", "2")
    s.text(x + 10, cy + 74, "HP1", "s", "start", "hp1")
    s.text(x + 10, cy + 112, "HP2", "s", "start", "hp2")
    s.bar(x + 50, cy + 62, 82, "hp1", h=12)
    s.bar(x + 50, cy + 100, 82, "hp2", h=12)
    for sx in (66, 112):
        s.star(x + sx, cy + 68, 7)
    s.star(x + 88, cy + 106, 7)
    # 4 every position 1+1
    x = xs[3]
    s.text(x + 10, cy + 70, "HP1", "s", "start", "hp1")
    s.text(x + 10, cy + 108, "HP2", "s", "start", "hp2")
    s.bar(x + 50, cy + 58, 70, "hp1", h=14)
    s.bar(x + 50, cy + 96, 70, "hp2", h=14)
    s.text(x + 130, cy + 70, "1", "b", "middle")
    s.text(x + 130, cy + 108, "1", "b", "middle")
    # 5 read counts per SNV, split by HP (alt only on the SNV's HP)
    x = xs[4]
    for k, (hp, alt) in enumerate([("hp1", 30), ("hp2", 0)]):
        y = cy + 48 + k * 34
        s.rect(x + 10, y - 9, 16, 18, hp, None, r=3)
        s.rect(x + 32, y - 6, 66, 12, "panel3", None, r=3)
        if alt:
            s.rect(x + 98, y - 6, alt, 12, "mut", None, r=3)
    s.text(x + 32, cy + 112, "ref", "s", "start", "ink2")
    s.text(x + 98, cy + 112, "alt", "s", "start", "mut")
    for i in range(4):
        s.arrow(xs[i] + cw + 1, cy + 80, xs[i + 1] - 1, cy + 80, c="ink2", sw=2, head=6)
    s.arrow(774, cy + 80, 796, cy + 80, c="ink2", sw=3, head=9)

    # 6 two inputs to the same program; 7 compare with the truth
    x6, x7 = 798, 1000
    for x, w, n, t1, t2 in [(x6, 192, 6, "兩種輸入", "同一個程式"), (x7, 192, 7, "和真值比", "找回幾群、樹形")]:
        s.rect(x, cy, w, 182, "on", None, r=8)
        s.circle(x + 16, cy + 16, 11, "ink2")
        s.text(x + 16, cy + 22, str(n), "s", "middle", "on")
        s.text(x + w / 2, cy + 146, t1, "b", "middle")
        s.text(x + w / 2, cy + 172, t2, "s", "middle", "ink2")
    for k, (lab, hp) in enumerate([("不加 HP", False), ("加 HP", True)]):
        y = cy + 50 + k * 54
        s.rect(x6 + 14, y - 18, 100, 36, "on", "line2", r=8, sw=2)
        if hp:
            s.rect(x6 + 20, y - 11, 6, 22, "hp1", None, r=2)
            s.rect(x6 + 28, y - 11, 6, 22, "hp2", None, r=2)
        s.text(x6 + 70 if hp else x6 + 64, y + 6, lab, "s", "middle")
        s.arrow(x6 + 118, y, x6 + 136, y, c="ink2", sw=2)
        tree_small(s, x6 + 166, y - 22, ["c1", "c2", "c3"], dx=14, dy=16, r=5)
    s.arrow(x6 + 192 + 1, cy + 80, x7 - 1, cy + 80, c="ink2", sw=2, head=6)
    tree_small(s, x7 + 56, cy + 34, ["c1", "c2", "c3"], dx=20, dy=28, r=8)
    s.text(x7 + 56, cy + 124, "真值", "s", "middle")
    s.text(x7 + 96, cy + 72, "↔", "h", "middle")
    tree_small(s, x7 + 140, cy + 34, ["c1", "c2", "c3"], dx=20, dy=28, r=8)
    s.text(x7 + 140, cy + 124, "重建", "s", "middle")

    # lower row: the two scores (11-16 review: clone level, not SNV-pair scores; user 11-14)
    y0 = 316
    s.rect(0, y0, 760, 243, "panel", None, r=10)
    s.text(16, y0 + 32, "找回一群：兩個方向都要 ≥ 80%", "h")
    tag(s, 680, y0 + 32, "示意", "demo")
    # truth clone = 10 green SNVs; two rebuilt groups
    ex = [(True, 9, 1, "收了 9／10 個綠色 SNV", "群裡 9／10 是綠色"),
          (False, 5, 5, "只收了 5／10 個綠色 SNV", "另一半被併進紫色群")]
    for k, (ok, g, p_, a1, a2) in enumerate(ex):
        x = 16 + k * 372
        y = y0 + 92
        mark(s, x + 12, y - 6, ok, r=8)
        s.text(x + 30, y, "重建的一群", "b")
        s.raw(f'<ellipse cx="{x + 170}" cy="{y + 46}" rx="150" ry="26" style="fill:none;stroke:var(--ink2);stroke-width:2"/>')
        dots = ["c1"] * g + ["c2"] * p_
        for j, c in enumerate(dots):
            s.circle(x + 170 + (j - (len(dots) - 1) / 2) * 26, y + 46, 9, c, "cellline", 1.2)
        s.text(x + 30, y + 104, a1, "s", "start", "ink2")
        s.text(x + 30, y + 132, a2, "s", "start", "ink2")
    s.circle(560, y0 + 32 - 6, 8, "c1", "cellline", 1.2)
    s.text(574, y0 + 32, "真值群", "s")

    ax = 776
    s.rect(ax, y0, 1200 - ax, 243, "panel", None, r=10)
    s.text(ax + 16, y0 + 32, "樹形完全對", "h")
    s.text(ax + 16, y0 + 64, "每群都找回，接的上層也一樣", "s", "start", "ink2")
    tree_small(s, ax + 90, y0 + 92, ["c1", "c2", "c3"], dx=26, dy=34, r=9)
    s.text(ax + 90, y0 + 196, "真值", "s", "middle")
    s.text(ax + 160, y0 + 140, "＝", "h", "middle")
    tree_small(s, ax + 230, y0 + 92, ["c1", "c2", "c3"], dx=26, dy=34, r=9)
    s.text(ax + 230, y0 + 196, "重建", "s", "middle")
    mark(s, ax + 330, y0 + 140, True, r=9)
    tag(s, ax + 16, y0 + 228, "示意", "demo")

    notes = ('這頁要看的是模擬怎麼產生答案、要問什麼。最上面是問題：全部 1+1、只有 SNV 時，加上 HP1、HP2，haploclone 能不能重建出一模一樣的樹。'
             '左邊是 diplosim 五步：隨機產生 5 個 clone 的樹；每個分支放新的 SNV，共 1,000 個；每個 SNV 隨機一半放 HP1、一半放 HP2；每個位置 HP1、HP2 各一份；最後產生每個 SNV 的 ref、alt 計數，alt 只在 SNV 那條 HP 上。'
             '右邊同一個程式跑不加 HP 和加 HP，再和真值比兩件事。左下是找回一群：重建的一群要收到真值群八成以上的 SNV，而且群裡八成以上來自它；左邊收了 9 個，算找回，右邊另一半被併走，不算。'
             '右下是樹形完全對：每群都找回，而且每群接的上層群也和真值一樣。')
    write_page("sim-method", page("sim-method", "模擬已知樹：SNV 各半放 HP，看加 HP 能找回幾群、樹形對不對", s, notes=notes))


# ---- p6 sim-result ----------------------------------------------------------------------

# Tree 7, haploclone seed 1 (= lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_first_run/map/, same rows as the batch
# results.tsv sim_seed 7 hc_seed 1). Truth clone -> colour as in tree7(): 6 root, 7 (0.42) c1, 9 (0.49) c2,
# 8 (0.34) c3, 5 (0.08) vessel. Each reconstructed clone lists (truth clone, SNV count) from map_*.tsv x truth.tsv.
T7COL = {"6": "ink", "7": "c1", "9": "c2", "8": "c3", "5": "vessel"}
T7_TRUTH = {"6": (None, 1.00, 500), "7": ("6", 0.42, 50), "8": ("7", 0.34, 190), "9": ("6", 0.49, 91), "5": ("9", 0.08, 169)}
T7_REC = {
    "base": {"0": (None, 1.00, [("6", 500)]), "1": ("0", 0.48, [("9", 84), ("7", 30), ("8", 7)]),
             "2": ("1", 0.08, [("5", 169)]), "3": ("0", 0.34, [("8", 183), ("7", 20), ("9", 7)])},
    "a1": {"0": (None, 1.00, [("6", 500)]), "1": ("0", 0.48, [("9", 89), ("7", 27), ("8", 12)]),
           "2": ("1", 0.08, [("5", 169)]), "3": ("1", 0.34, [("8", 178), ("7", 23), ("9", 2)])},
}


R7 = ROOT / "lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat"


def ofat_rows():
    """cell -> (true clones, found base, found A1, diff, ci lo, ci hi, exact base, exact A1) from summary_c01-c11.txt."""
    out = {}
    for line in open(R7 / "summary_c01-c11.txt"):
        f = line.split()
        if len(f) < 12 or not f[0].startswith("c") or not f[1].isdigit():
            continue
        lo, hi = (float(x.strip("[],")) for x in (f[6], f[7]))
        out[f[0]] = (float(f[2]), float(f[3]), float(f[4]), float(f[5]), lo, hi,
                     int(f[8].split("/")[0]), int(f[9].split("/")[0]))
    return out


def p6():
    s = S("p6", 1200, 520)
    d = ofat_rows()
    panels = [("改 depth（×）", "purity 0.9、5 群", [("30", "c02_depth30"), ("60", "c01_center"),
                                                ("120", "c03_depth120"), ("400", "c04_depth400")], 1),
              ("改 purity", "60×、5 群", [("0.3", "c05_pur0.3"), ("0.5", "c06_pur0.5"),
                                          ("0.7", "c07_pur0.7"), ("0.9", "c01_center")], 3),
              ("改 clone 數", "60×、purity 0.9", [("3", "c08_clone3"), ("5", "c01_center"),
                                                   ("8", "c09_clone8"), ("12", "c10_clone12")], 1),
              ("改 SNV 數", "60×、0.9、5 群", [("1,000", "c01_center"), ("5,000", "c11_snv5000")], 0)]
    W, G, top, h = 285, 20, 124, 190
    for k, (title, fixed, levels, center) in enumerate(panels):
        x0 = k * (W + G)
        s.rect(x0, 0, W, 368, "panel", None, r=10)
        s.text(x0 + 16, 32, title, "h")
        s.text(x0 + 16, 60, fixed, "s", "start", "ink2")
        ax0, ax1 = x0 + 66, x0 + W - 24

        def yv(v):
            return top + h - v * h
        for g in (0, .5, 1):
            s.line(ax0, yv(g), ax1, yv(g), "line", 1.5)
            s.text(ax0 - 8, yv(g) + 6, f"{int(g * 100)}%", "n", "end", "mute")
        nl = len(levels)
        xs = [ax0 + 26 + i * (ax1 - ax0 - 52) / 3 for i in range(nl)] if nl == 4 else [ax0 + 60, ax1 - 60]
        if title == "改 SNV 數":
            s.text(x0 + 16, 88, "（樹和中心點不同）", "s", "start", "stdis")
        pts = {"base": [], "a1": []}
        for i, (lab, cell) in enumerate(levels):
            tc, fb, fa, diff, lo, hi, eb, ea = d[cell]
            pts["base"].append((xs[i], yv(fb / tc)))
            pts["a1"].append((xs[i], yv(fa / tc)))
            if i == center:
                s.rect(xs[i] - 26, top - 8, 52, h + 16, "hl", None, r=6)
            s.text(xs[i], top + h + 30, lab, "b", "middle")
            if lo > 0 and diff >= 0.3:
                mark(s, xs[i] - 34, top - 22, True, r=8)
                s.text(xs[i] - 20, top - 16, f"+{diff:.2f} 群", "s", "start", "c4")
        for mode, col in (("base", "ink2"), ("a1", "hp1")):
            ps = pts[mode]
            for (p, q) in zip(ps, ps[1:]) if title != "改 SNV 數" else []:   # c11 trees differ from c01: no line
                s.line(p[0], p[1], q[0], q[1], col, 3)
            for x, y in ps:
                s.circle(x, y, 7, col, "on", 2)
    # legend
    # legend, laid out by text width so the centre setting fits on one row (user 11-15)
    x = 0
    s.text(x, 400, "找回的群比例", "b")
    x += width("找回的群比例", 20) + 22
    for lab, col in (("不加 HP", "ink2"), ("加 HP", "hp1")):
        s.circle(x + 7, 394, 7, col, "on", 2)
        s.text(x + 20, 400, lab, "s", "start", col)
        x += 20 + width(lab, 18) + 18
    s.rect(x, 382, 24, 24, "hl", None, r=4)
    cen = "中心點（60×、purity 0.9、5 群、1,000 SNV）"
    s.text(x + 30, 400, cen, "s", "start", "ink2")
    x += 30 + width(cen, 18) + 18
    mark(s, x + 8, 394, True, r=8)
    thr = "過門檻（≥ 0.3 群、CI 不含 0）"
    s.text(x + 24, 400, thr, "s", "start", "c4")
    tag(s, 1200 - width("實際結果", 18) - 24, 400, "實際結果", "real")
    # conclusions
    items = [("深度越低，加 HP 幫越多", "30× 多 0.90 群；400× 幾乎沒差", "c4"),
             ("purity 0.3：完全沒差", "10 棵樹兩種一模一樣", "mut"),
             ("60×：兩種都只找回約 2／5 群", "樹形完全對 0／20（兩種都是）", "mut")]
    BW, BG = 388, 18   # three boxes under four panels
    for k, (a1, b1, col) in enumerate(items):
        x = k * (BW + BG)
        s.rect(x, 428, BW, 88, "hl" if k == 2 else "on", "line2", r=10, sw=1.5)
        mark(s, x + 24, 460, col == "c4", r=8)
        s.text(x + 44, 466, a1, "b")
        s.text(x + 44, 500, b1, "s", "start", "ink2")

    notes = ('這頁要看的是：深度越低，加 HP 多找回越多群；但在 60× 時，兩種都只找回約五分之二的群。'
             '上面四張圖每次只改一個設定，黃底是中心點：60×、purity 0.9、5 群。灰色是不加 HP，藍色是加 HP，縱軸是找回的群比例。'
             '左邊改深度：30× 時加 HP 多找回 0.9 群，過了事先定的門檻；到 400× 就幾乎沒差。'
             '第二張改 purity：0.3 完全沒差，0.7 過門檻。第三張改 clone 數：每組都多一點，但沒過門檻。'
             '最右邊改 SNV 數：5,000 個時加 HP 多找回 0.85 群，也過門檻；但 SNV 數一改，隨機產生的樹也跟著變，所以 1,000 和 5,000 兩點不能直接比。'
             '下面右邊黃色這張最重要：60× 時兩種樹形都 0 次完全對。')
    write_page("sim-result", page("sim-result", "深度越低，加 HP 多找回越多群；但 60× 時兩種都只找回約 2／5 群", s, notes=notes))


# ---- p6b sim-shape (11-15): what a well- vs badly-rebuilt truth tree looks like ----------------
# Source: lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat/per_clone_c01-c10.tsv (per truth clone: CCF, gap to the
# nearest other clone incl. the truncal one, found in how many of 2 seeds per mode). c01 (60x) and c04 (400x)
# share the same 10 truth trees. Good example = tree 1, bad example = tree 7 (same tree as sim-why, E-1).

def per_clone():
    return list(csv.DictReader(open(R7 / "per_clone_c01-c10.tsv"), delimiter="\t"))


def found_of(rows, cell, tree):
    """Mean clones found per run (both modes, both seeds) for one tree in one cell."""
    rs = [r for r in rows if r["cell"] == cell and r["tree"] == str(tree)]
    return sum(int(r["found_base"]) + int(r["found_a1"]) for r in rs) / 4, len(rs)


BINS = [("< 0.05", 0, .05), ("0.05–0.1", .05, .10), ("0.1–0.2", .10, .20), ("≥ 0.2", .20, 9)]


def bin_rate(rows, cell, lo, hi):
    rs = [r for r in rows if r["cell"] == cell and r["parent"] != "root" and lo <= float(r["gap"]) < hi]
    return sum(int(r["found_base"]) + int(r["found_a1"]) for r in rs) / (4 * len(rs)), len(rs)


def draw_tree(s, rows, tree, pos, col, dx=21):
    """Truth tree from per_clone rows; pos: clone -> (x, y); labels = CCF."""
    rs = {r["clone"]: r for r in rows if r["cell"] == "c04_depth400" and r["tree"] == str(tree)}
    for c, r in rs.items():
        if r["parent"] != "root":
            edge(s, pos[r["parent"]], pos[c])
    for c, r in rs.items():
        x, y = pos[c]
        node(s, x, y, col.get(c, "ink"), 13)
        s.text(x + dx, y + 7, f"{float(r['ccf']):.2f}", "b", "start", col.get(c, "ink"))
    return rs


def p6b():
    s = S("p6b", 1200, 520)
    rows = per_clone()
    TOP = 352
    # left: good tree (tree 1), middle: bad tree (tree 7)
    ex = [(0, "分得好：第 1 棵樹", 1, "c4",
           {"6": (100, 74), "7": (100, 128), "8": (100, 182), "1": (50, 240), "9": (150, 240)},
           {"6": "ink", "7": "c1", "8": "c2", "1": "c3", "9": "vessel"}, "相鄰 CCF 差 0.19–0.26"),
          (395, "分不好：第 7 棵樹", 7, "mut",
           {"6": (100, 74), "9": (50, 150), "7": (150, 150), "5": (50, 230), "8": (150, 230)},
           {"6": "ink", "7": "c1", "9": "c2", "8": "c3", "5": "vessel"}, "0.49、0.42、0.34 差 < 0.1")]
    for x0, title, tree, tc, pos, col, note in ex:
        s.rect(x0, 0, 380, TOP - 16, "panel", None, r=10)
        mark(s, x0 + 24, 28, tc == "c4", r=9)
        s.text(x0 + 44, 34, title, "h")
        pos = {c: (x0 + x, y) for c, (x, y) in pos.items()}
        draw_tree(s, rows, tree, pos, col, 30 if tree == 7 else 21)
        if tree == 7:   # dashed ring on the three clones whose CCFs sit within 0.1 of each other
            for c in ("9", "7", "8"):
                s.raw(f'<circle cx="{pos[c][0]}" cy="{pos[c][1]}" r="21" style="fill:none;stroke:var(--stdis);stroke-width:2.5" stroke-dasharray="5 4"/>')
        s.text(x0 + 16, 310, note, "s", "start", "stdis" if tree == 7 else "ink2")
        # results: 400x and 60x, clones found / 5
        for j, (lab, cell) in enumerate([("400×", "c04_depth400"), ("60×", "c01_center")]):
            f, n = found_of(rows, cell, tree)
            y = 96 + j * 96
            s.text(x0 + 300, y, f"{lab} 找回", "b", "middle", "ink2")
            s.text(x0 + 300, y + 40, f"{f:g}／{n} 群", "big", "middle", "c4" if f == n else "ink")
        s.line(x0 + 240, 60, x0 + 240, 280, "line2", 1.5, dash=True)
    # right: found share vs CCF gap, 5-clone trees, 400x vs 60x (mean of both modes)
    x0 = 790
    s.rect(x0, 0, 410, TOP - 16, "panel", None, r=10)
    s.text(x0 + 16, 34, "群被找回的比例", "h")
    tag(s, x0 + 200, 34, "實際結果", "real")
    ax0, ax1, top, h = x0 + 66, x0 + 394, 80, 186

    def yv(v):
        return top + h - v * h
    for g in (0, .5, 1):
        s.line(ax0, yv(g), ax1, yv(g), "line", 1.5)
        s.text(ax0 - 8, yv(g) + 6, f"{int(g * 100)}%", "n", "end", "mute")
    xs = [ax0 + 30 + i * (ax1 - ax0 - 60) / 3 for i in range(4)]
    for i, (lab, lo, hi) in enumerate(BINS):
        s.text(xs[i], top + h + 26, lab, "s", "middle")
    s.text((ax0 + ax1) / 2, top + h + 54, "和 CCF 最近的另一群差多少", "s", "middle", "ink2")
    for lab, cell, colr in (("400×", "c04_depth400", "ink"), ("60×", "c01_center", "stdis")):
        ps = [(xs[i], yv(bin_rate(rows, cell, lo, hi)[0])) for i, (_, lo, hi) in enumerate(BINS)]
        for p, q in zip(ps, ps[1:]):
            s.line(p[0], p[1], q[0], q[1], colr, 3)
        for x, y in ps:
            s.circle(x, y, 7, colr, "on", 2)
        if cell == "c01_center":
            s.text(ps[-1][0] + 26, ps[-1][1] + 42, lab, "b", "end", colr)
        else:
            s.text(ps[-1][0], ps[-1][1] - 16, lab, "b", "middle", colr)
    # bottom: three features
    exact = {"c04_depth400": [1, 3, 5], "c08_clone3": [2, 5, 6]}  # trees with >= 1 exact run (summary_c01-c10.txt)
    shapes = []
    for cell, trees in exact.items():
        for t in trees:
            par = [r["parent"] for r in rows if r["cell"] == cell and r["tree"] == str(t)]
            shapes.append("線" if max(par.count(p) for p in set(par)) == 1 else "分支")
    n_lin, n_br = shapes.count("線"), shapes.count("分支")
    close = {}
    for cell in ("c09_clone8", "c10_clone12"):
        g = [float(r["gap"]) for r in rows if r["cell"] == cell]
        close[cell] = sum(x < .1 for x in g) / len(g)
    near = [bin_rate(rows, "c04_depth400", lo, hi) for _, lo, hi in BINS[:2]]
    near400 = sum(r * n for r, n in near) / sum(n for _, n in near)
    items = [(True, "差得開才分得好", f"完全對的 {n_lin + n_br} 棵：{n_lin} 條線、{n_br} 棵分支"),
             (False, "差 < 0.1 的群多半被併掉", f"400× 也只找回約 {near400:.0%}"),
             (False, "群越多，越擠", f"8 群、12 群：差 < 0.1 的佔 {close['c09_clone8']:.0%}、{close['c10_clone12']:.0%}")]
    W, G = 388, 18
    for k, (ok, a, b) in enumerate(items):
        x = k * (W + G)
        s.rect(x, TOP + 4, W, 100, "on", "line2", r=10, sw=1.5)
        mark(s, x + 24, TOP + 44, ok, r=8)
        s.text(x + 44, TOP + 50, a, "b")
        s.text(x + 44, TOP + 86, b, "s", "start", "ink2")
    s.text(0, 512, "比例＝加和不加 HP 平均；每點 10 棵樹的非主幹群", "s", "start", "mute")

    notes = ('這頁看哪種真值樹分得好、哪種分不好。左邊是第 1 棵樹，相鄰兩群的 CCF 都差將近 0.2 以上，400× 時五群全部找回。'
             '中間是下一頁會細講的第 7 棵樹，0.49、0.42、0.34 三群擠在一起，400× 也只找回 3 群。'
             '不過到 60×，兩棵都只找回 2 群。右邊把所有群放在一起看：橫軸是這一群和 CCF 最近的另一群差多少。'
             '400× 時差到 0.1 以上就幾乎都找得回來，60× 要差到 0.2 以上才有六成。'
             '下面三點：差得開才分得好，樹是一條線還是有分支不影響；差不到 0.1 的群多半被併掉；群越多，CCF 越擠，8 群、12 群時大部分群都差不到 0.1。')
    write_page("sim-shape", page("sim-shape", "每群 CCF 都和別群差得開，樹才分得好；差不到 0.1 的群多半被併掉", s, notes=notes))


# ---- p7 sim-why -------------------------------------------------------------------------
# 11-16 redesign (user): even SNV-only, all-1+1 trees cannot be fully rebuilt; close CCF and low depth
# are the two blockers; HP cannot make up for them. Numbers: lab_report/haploclone_reconstruction/2026-11-15_close_ccf_oracle/
# README §3 (haploclone and per-SNV ceiling, 80/80 rule, center purity 0.9, 5 clones, 1,000 SNV) and
# a normal approximation of the binomial VAF spread for the 0.49 / 0.42 clones of tree 7 (BRIEF).

OR_DEPTH = [("30", 0.60, 1.50, 1.70), ("60", 1.60, 1.95, 2.40), ("120", 2.10, 2.35, 3.00), ("400", 3.55, 3.60, 3.70)]


def sep(depth, hp, pu=0.9, a=0.49, b=0.42):
    """VAF of two clones and their gap divided by the per-SNV spread (normal approx of binomial)."""
    import math
    n, f = (depth / 2, 1.0) if hp else (depth, 0.5)
    va, vb = pu * a * f, pu * b * f
    p = (va + vb) / 2
    return va, vb, math.sqrt(p * (1 - p) / n), (va - vb) / math.sqrt(p * (1 - p) / n)


def p7():
    import math
    s = S("p7", 1200, 456)

    # a: close CCF -> VAF clouds overlap (computed). 11-16 user comment: HP panel removed, two panels (F-9)
    s.rect(0, 0, 592, 300, "panel", None, r=10)
    s.text(16, 32, "① CCF 相近：VAF 重疊", "h")
    w = width("計算值", 18) + 24
    tag(s, 592 - 14 - w, 32, "計算值", "demo")
    x0, x1, v0, v1 = 90, 570, 0.08, 0.34
    X = lambda v: x0 + (v - v0) / (v1 - v0) * (x1 - x0)
    s.circle(100, 66, 7, "c2", "cellline")
    s.text(112, 72, "0.49 群", "s", "start", "c2")
    s.circle(210, 66, 7, "c1", "cellline")
    s.text(222, 72, "0.42 群", "s", "start", "c1")
    for row, (d, base) in enumerate([(60, 140), (400, 212)]):
        va, vb, sd, _ = sep(d, False)
        s.line(x0, base, x1, base, "line2", 1.5)
        s.text(16, base - 8, f"{d}×", "b")
        for v, col in [(va, "c2"), (vb, "c1")]:
            pts = []
            for i in range(81):
                x = v0 + (v1 - v0) * i / 80
                pts.append((X(x), base - 62 * math.exp(-0.5 * ((x - v) / sd) ** 2) * (0.0202 / sd) ** 0.6))
            s.path("M" + " L".join(f"{p:.1f} {q:.1f}" for p, q in pts), col, 3)
    s.text(x1, 234, "VAF", "s", "end")
    s.text(16, 262, "就算已知真值 CCF，差 < 0.1 的群", "s")
    s.text(16, 288, "60× 只找回 0–10%，400× 20–57%", "s")

    # b: low depth -> fewer clones found, even with true CCF known (actual)
    s.rect(608, 0, 592, 300, "panel", None, r=10)
    s.text(624, 32, "② 深度低：找回更少", "h")
    w = width("實際結果", 18) + 24
    tag(s, 1200 - 14 - w, 32, "實際結果", "real")
    px0, px1, py0, py1 = 680, 1170, 236, 108   # y for 0 and 5 clones
    Y = lambda c: py0 + (py1 - py0) * c / 5
    for c in (0, 5):
        s.line(px0 - 10, Y(c), px1 + 6, Y(c), "line" if c == 0 else "ink2", 1.5, dash=(c == 5))
        s.text(px0 - 18, Y(c) + 6, str(c), "n", "end")
    s.text(px1 + 6, Y(5) - 8, "真值 5 群", "s", "end")
    xs = [px0 + 30 + i * (px1 - px0 - 60) / 3 for i in range(4)]
    for x, (lab, *_r) in zip(xs, OR_DEPTH):
        s.text(x, 262, f"{lab}×", "b", "middle")
    for k, col, dash in [(3, "stdis", True), (1, "ink2", False), (2, "hp1", False)]:
        ys = [Y(r[k]) for r in OR_DEPTH]
        for i in range(3):
            s.line(xs[i], ys[i], xs[i + 1], ys[i + 1], col, 3, dash=dash)
        for x, y in zip(xs, ys):
            s.circle(x, y, 6, col, "on", 2)
    s.text(xs[1] + 10, Y(1.60) + 26, "60× 約 2 群", "s", "start")
    lx = 624
    for col, dash, lab in [("ink2", False, "不加 HP"), ("hp1", False, "加 HP"), ("stdis", True, "已知真值 CCF")]:
        s.line(lx, 66, lx + 24, 66, col, 3, dash=dash)
        s.text(lx + 30, 72, lab, "s", "start", col)
        lx += 30 + width(lab, 18) + 18
    s.text(624, 290, "縱軸：找回幾群（共 5 群）", "s")

    # bottom: can / cannot prove
    s.rect(0, 318, 1200, 138, "panel", None, r=10)
    check(s, 16, 356)
    s.text(42, 356, "能證明", "b")
    s.text(42, 392, "只有 SNV、全部 1+1、1,000 SNV、purity 0.9：", "s")
    s.text(42, 420, "只看 read 計數，CCF 相近的群原理上就分不開", "s")
    s.line(600, 336, 600, 438, "line2", 1.5, dash=True)
    check(s, 616, 356, False)
    s.text(642, 356, "不能證明", "b")
    s.text(642, 392, "加入同一條 read 上的共現後也分不開", "s")
    s.text(642, 420, "（模擬還沒測）", "s")
    notes = ('這頁要看的是：模擬器現在只放 SNV，而且全部是 1+1，這已經是最簡單的情況，樹還是重建不完整。原因有兩個。'
             '左邊是第一個原因，CCF 相近。用第 7 棵樹的 0.49 和 0.42 兩群算：60× 時兩群的 VAF 幾乎疊在一起，400× 才稍微分開。'
             '所以就算已知真值 CCF，差不到 0.1 的群，60× 只找回一成以下，400× 也只有兩成到五成多。'
             '右邊是第二個原因，深度低。灰色不加 HP，藍色加 HP，棕色虛線是已知真值 CCF 時能找回幾群；60× 時三條都只有兩群左右，離 5 群很遠。'
             '下面：這能說明只靠 read 計數，CCF 相近的群原理上分不開；但加入同一條 read 上的共現後會不會好，模擬還沒測。')
    html = page("sim-why", P7_TITLE, s, notes=notes)
    # break the two-part title at the colon (user 11-16 page 9)
    html = html.replace("不完整：", "不完整：<br>", 1)
    write_page("sim-why", html)


P7_TITLE = "只有 SNV、全部 1+1，樹就重建不完整：CCF 相近與深度低都分不開"


if __name__ == "__main__":
    # 11-15: sim-method / sim-why live versions were normalized by the Slides editor; regenerate only what is asked
    for f in (sys.argv[1:] or ["p5", "p6", "p7"]):
        globals()[f]()
