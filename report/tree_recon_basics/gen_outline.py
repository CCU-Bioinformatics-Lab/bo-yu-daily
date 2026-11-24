"""(2026-11-24 user comment, v3: outline = 1 diplosim HP trees reasonable? 2 HG008 tree + single-cell check again;
3 diplosim tree vs HG008 tree. Background row and status column removed.)
(2026-11-24 user comment: right-side status text removed; task 3 (119-cell tree) removed; title no longer says 三項.)
Page 1 (outline): where the three 11-18 meeting tasks stand (W-3: no cover, page 1 is the outline).

User 2026-11-24 picked layout B (split by the 11-18 to-do list) after two outline reviews (P-1); page numbers are not
written on the page (user). Status per task, honest wording from the reviews:
  background: reconstruction relies on CCF; hypothesis = HP helps; first test (11-12 hp_vs_base) saw no improvement.
  1 simulator vs real data: compared HP split, SNV stays on its HP (HG008), main clone share (does not match);
    the open list of comparison options is not finished -> "→".
  2 simple condition: fixed-parameter trees, seed 1-20 at 40x: 12 linear, 8 branching (page tree-types);
    haploclone reconstruction vs truth not on the slides yet -> "→".
  3 HG008 single cells: so far only used to check the 8-line tree, no independent tree -> "✗".
Icons (report/ICONS.md): evolution tree, HP bars + star, dice, ✓/✗, cell circles, flow arrow (cells -> tree).
Cold read 2026-11-24: HP bars labelled; ✓/✗ items named; task 3 icon = cells -> tree (was magnifier).
"""
from slidekit import S, page, write_page

W, H = 1200, 560
s = S("outline", W, H)
ROW_H, GAP = 176, 16
TX = 210


def mini_tree(x, y, kind, r=10):
    if kind == "linear":
        pts = [(x, y - 34), (x, y), (x, y + 34)]
        s.line(x, y - 34, x, y + 34, "line2", 3)
    else:
        pts = [(x, y - 30), (x - 20, y + 26), (x + 20, y + 26)]
        s.line(*pts[0], *pts[1], "line2", 3)
        s.line(*pts[0], *pts[2], "line2", 3)
    for (px, py), c in zip(pts, ("c1", "c2", "c3")):
        s.circle(px, py, r, c, "cellline", 1.5)


def hp_pair(x, y, w=56):
    s.bar(x, y - 7, w, "hp1", 9)
    s.bar(x, y + 9, w, "hp2", 9)
    s.star(x + w * 0.35, y - 7, 9, "mut")


def dice(x, y, r=17):
    s.rect(x - r, y - r, 2 * r, 2 * r, "on", "ink2", r=5, sw=2)
    for dx, dy in [(-.45, -.45), (.45, .45), (0, 0), (-.45, .45), (.45, -.45)]:
        s.circle(x + dx * r, y + dy * r, 3, "ink2")


def row(i, label, title, sub):
    y0 = i * (ROW_H + GAP)
    s.rect(0, y0, W, ROW_H, "panel", r=12)
    cy = y0 + ROW_H / 2
    if label:
        s.circle(TX - 2, cy - 16, 15, "ink")
        s.text(TX - 2, cy - 9, label, "b", "middle", "on")
        tx = TX + 26
    else:
        tx = TX - 16
    s.text(tx, cy - 8, title, "h", "start", "ink")
    s.text(TX - 16, cy + 34, sub, "s", "start", "ink2")
    return y0, cy


# 1 diplosim's HP trees: are they reasonable?
y0, cy = row(0, "1", "diplosim 模擬器生出的 HP 演化樹合不合理",
             "CONIPHER 架構加上 HP：每個 SNV 各 50% 落在 HP1 或 HP2；後代 SNV 留在原 HP（ISA）")
dice(28, cy, r=15)
mini_tree(72, cy, "linear")
hp_pair(94, cy, 40)
s.text(140, cy - 1, "HP1", "s", "start", "hp1")
s.text(140, cy + 23, "HP2", "s", "start", "hp2")

# 2 HG008 tree and single-cell check, again
y0, cy = row(1, "2", "重講 HG008 演化樹重建和單細胞驗證",
             "8 株選殖株依共有 SNV 排出參考樹，再用 119 顆單細胞檢查")
for j in range(8):
    s.circle(16 + (j % 4) * 22, cy - 12 + (j // 4) * 24, 9, "on", "cellline", 1.5)
s.arrow(102, cy, 122, cy, None, "ink2", 3, head=8)
mini_tree(150, cy, "branch", r=9)

# 3 diplosim tree vs HG008 tree
y0, cy = row(2, "3", "diplosim 模擬演化樹和 HG008 演化樹比較",
             "HP 兩邊都大致各半；main clone 的 SNV：模擬 50%、HG008 約 96%")
mini_tree(44, cy, "linear")
s.text(96, cy + 8, "vs", "b", "middle", "ink2")
mini_tree(148, cy, "linear")
s.text(44, cy + 66, "模擬", "s", "middle", "ink2")
s.text(148, cy + 66, "HG008", "s", "middle", "ink2")

TITLE = "diplosim 的 HP 演化樹，和 HG008 演化樹比"
NOTES = ("這頁是今天的三段。"
         "第一段看 diplosim 模擬器生出來的 HP 演化樹合不合理：它用 CONIPHER 的架構，加上每個 SNV 各一半機率落在 HP1 或 HP2，而且後代的 SNV 留在原來那條 HP，也就是 ISA。"
         "第二段重講 HG008 的演化樹怎麼建：8 株選殖株依共有的 SNV 排出參考樹，再用 119 顆單細胞檢查這棵樹。"
         "第三段把 diplosim 模擬的樹和 HG008 的樹放在一起比：HP 兩邊都大致各半，但 main clone 的 SNV 比例，模擬是 50%，HG008 約 96%。")

write_page("outline", page("outline", TITLE, s, notes=NOTES))
