"""(2026-11-25 user: denominator changed to 10,000; 37 failed runs shown as a footnote line.)
(2026-11-24 user: counts switched to the 10,000-run census, select/shapes_10000.tsv via tools/diplosim_tree_shape_census.py;
 37 runs failed, 9,963 classified; reproduces 3,335 linear and all 200 earlier shapes.)
(2026-11-24 user: moved after hg008-vs-sim on the page; 10,000-run funnel removed by comment.)
New page before hg008-vs-sim (sim-tree-types, user 2026-11-24): the same HG008 parameters give different trees.

Data (no new run): lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/
  - tree_shapes.tsv: 200 runs (seed 1-200, seed 181 -> 201), --n-clones 4 --n-snv 4000 --prop-truncal-snvs 0.98
    --coverage 56, purity 1: linear 62, fork_root 96 (main clone splits in two, one side goes on), fork_below 42
    (one level below main clone, then splits).
  - select/all_trees.tsv (plan C): 10,000 seeds, 9,963 ran; linear 3,335 (33.5%); + SNVs decreasing 537 (5.4%);
    + CCF within +-0.10 of HG008 22 (0.22%); closest = seed 5825 (next page).
Sketch approved by the user 2026-11-24 (layout option "new page before page 20").
"""
from slidekit import S, page, write_page

W, H = 1200, 480
s = S("sim-tree-types", W, H)


def dice(x, y, r=16):
    s.rect(x - r, y - r, 2 * r, 2 * r, "on", "ink2", r=5, sw=2)
    for dx, dy in [(-.45, -.45), (.45, .45), (0, 0), (-.45, .45), (.45, -.45)]:
        s.circle(x + dx * r, y + dy * r, 3, "ink2")


# settings row: one parameter set, only the seed changes
dice(22, 22)
s.text(52, 30, "diplosim 同一組設定跑 10,000 次：4 群、4,000 個 SNV、main clone 98%、純腫瘤；只換亂數 seed", "b", "start", "ink")

# three tree shapes from 200 runs
CW, GAP, TOP = 380, 30, 56
COL = {"main": "c1", "a": "c2", "b": "c6", "c": "c5"}


def node(x, y, k):
    s.circle(x, y, 19, COL[k], "cellline", 1.5)


def edge(p, q):
    s.line(p[0], p[1], q[0], q[1], "line2", 4)


cards = [
    ("直線（HG008 是這種）", "3,335／10,000 次", "33.4%",
     {"main": (0, 0), "a": (0, 50), "b": (0, 100), "c": (0, 150)}, [("main", "a"), ("a", "b"), ("b", "c")]),
    ("main clone 下分兩支，一支再往下", "4,795／10,000 次", "48.0%",
     {"main": (0, 0), "a": (-46, 60), "b": (46, 60), "c": (-46, 120)}, [("main", "a"), ("main", "b"), ("a", "c")]),
    ("main clone 下一層才分兩支", "1,833／10,000 次", "18.3%",
     {"main": (0, 0), "a": (0, 55), "b": (-46, 115), "c": (46, 115)}, [("main", "a"), ("a", "b"), ("a", "c")]),
]
for i, (name, n, pct, pos, edges) in enumerate(cards):
    x0 = i * (CW + GAP)
    s.rect(x0, TOP, CW, 384, "panel", r=12)
    s.text(x0 + CW / 2, TOP + 36, name, "b", "middle", "ink")
    cx, cy = x0 + CW / 2, TOP + 90
    abs_pos = {k: (cx + dx * 1.35, cy + dy * 1.35) for k, (dx, dy) in pos.items()}
    for a, b in edges:
        edge(abs_pos[a], abs_pos[b])
    for k, p in abs_pos.items():
        node(*p, k)
    s.text(x0 + CW / 2 - 12, TOP + 352, pct, "big", "end", "mut" if i == 0 else "ink")
    s.text(x0 + CW / 2, TOP + 350, n, "s", "start", "ink2")

s.text(W / 2, 470, "另有 37／10,000 次（0.4%）因隨機亂數產生的位置重複而停止，沒有產生樹", "s", "middle", "ink2")

TITLE = "同樣的 HG008 參數，每次長出不同的樹"
NOTES = ("這頁要看的是：同一組參數，diplosim 每次長出來的樹都不一樣。"
         "最上面是設定，照 HG008 給 4 群、4,000 個 SNV、main clone 98%、純腫瘤，唯一改變的是亂數的 seed。"
         "下面是跑 10,000 次的結果，比例都以 10,000 次為分母。只有三種樹形：直線 3,335 次，33.4%；main clone 下面分兩支、其中一支再往下 4,795 次，48.0%；main clone 下面先接一層，才分兩支 1,833 次，18.3%。另外 37 次，0.4%，因為隨機亂數產生的位置重複而停止，沒有產生樹。HG008 是左邊的直線。上一頁那棵就是從這 10,000 次裡挑出來的。"
         "這說明 diplosim 的樹形是亂數決定的，參數沒有指定樹形；上一頁那棵像 HG008 的樹，是從很多次模擬裡挑出來的，不是每次都長這樣。")

write_page("sim-tree-types", page("sim-tree-types", TITLE, s, notes=NOTES))
