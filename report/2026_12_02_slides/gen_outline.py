"""Page 1 (outline): where the three 11-25 meeting to-dos stand (W-3: no cover, page 1 is the outline).

Sketch agreed by the user 2026-11-25 (BRIEF.md page 1):
  ✓ 1 re-check the 8-line phasing and HP labelling -> pages 2-3
  → 2 revisit simulator parameters from evolution (not started)
  → 3 explore validation methods (not started)
  paused: new haploclone experiments (user 2026-11-24)
Icons (report/ICONS.md only): cells (8 lines) -> HP bars + red star; dice (50%) + evolution tree;
magnifier with a tree in the lens. Status pills on the right; no English line names.
"""
from slidekit import S, page, write_page, lib

W, H = 1200, 600
s = S("outline", W, H)
ROW_H, GAP = 150, 14
PAUSE_H = H - 3 * (ROW_H + GAP)
TX = 340  # text column


def mini_tree(x, y, r=9):
    pts = [(x, y - 30), (x - 18, y + 24), (x + 18, y + 24)]
    s.line(*pts[0], *pts[1], "line2", 3)
    s.line(*pts[0], *pts[2], "line2", 3)
    for (px, py), c in zip(pts, ("c1", "c2", "c3")):
        s.circle(px, py, r, c, "cellline", 1.5)


def pill(x, y, text, col):
    w = lib.width(text, 18) + 28
    s.rect(x - w, y - 22, w, 34, None, col, r=17, sw=2)
    s.text(x - w / 2, y + 1, text, "s", "middle", col)


def status(x, y, kind):
    col = {"done": "c4", "todo": "ink2"}[kind]
    s.circle(x, y, 18, "on", col, 3)
    s.text(x, y + 8, "✓" if kind == "done" else "→", "b", "middle", col)


def row(i, num, title, kind, right, rcol):
    y0 = i * (ROW_H + GAP)
    s.rect(0, y0, W, ROW_H, "panel", r=12)
    cy = y0 + ROW_H / 2
    status(TX - 40, cy, kind)
    s.text(TX, cy + 8, f"{num}  {title}", "h", "start", "ink")
    pill(W - 24, cy, right, rcol)
    return cy


# 1 re-check phasing / HP labels: 8 lines -> HP bars with an SNV
cy = row(0, "1", "回查八株分相與 HP 標記流程", "done", "→ 第 2–3 頁", "c4")
for j in range(8):
    s.circle(22 + (j % 4) * 20, cy - 22 + (j // 4) * 22, 8, "on", "cellline", 1.5)
s.text(52, cy + 42, "8 株", "s", "middle", "ink2")
s.arrow(104, cy - 10, 128, cy - 10, None, "ink2", 3, head=8)
s.bar(140, cy - 24, 64, "hp1", 10)
s.bar(140, cy + 2, 64, "hp2", 10)
s.star(162, cy - 24, 9, "mut")
s.text(212, cy - 17, "HP1", "s", "start", "hp1")
s.text(212, cy + 9, "HP2", "s", "start", "hp2")
s.text(172, cy + 42, "1 個 SNV", "s", "middle", "mut")

# 2 simulator parameters seen from evolution: dice (50% HP) + tree
cy = row(1, "2", "從演化角度重看模擬參數", "todo", "未開始", "ink2")
r = 20
dx, dy = 60, cy - 8
s.rect(dx - r, dy - r, 2 * r, 2 * r, "on", "ink2", r=5, sw=2)
for ox, oy in [(-.45, -.45), (.45, .45), (0, 0), (-.45, .45), (.45, -.45)]:
    s.circle(dx + ox * r, dy + oy * r, 3, "ink2")
s.text(dx, cy + 44, "HP 各 50%", "s", "middle", "ink2")
mini_tree(170, cy - 4)

# 3 explore validation methods: magnifier with a tree in the lens
cy = row(2, "3", "探索驗證方式", "todo", "未開始", "ink2")
mx, my = 100, cy - 6
s.line(mx + 30, my + 30, mx + 56, my + 56, "ink2", 9)
s.circle(mx, my, 42, "on", "ink2", 4)
mini_tree(mx, my + 2, r=7)

# paused row
y0 = 3 * (ROW_H + GAP)
s.rect(0, y0, W, PAUSE_H, "on", "line2", r=12, dash=True)
cy = y0 + PAUSE_H / 2
s.text(TX - 40, cy + 8, "暫停", "b", "middle", "mute")
s.text(TX, cy + 8, "haploclone 新實驗", "h", "start", "mute")
pill(W - 24, cy, "11-24 使用者暫停", "mute")

TITLE = "上週疑問：各株 HP 編號不同，97.7% 一致從哪來"
NOTES = ("先接回 11-25 的週會。那次留了三項待辦。"
         "老師上週問：八株是各自分相的，HP1、HP2 只是每個區塊裡的相對編號，各株之間不一定對得上，那 97.7% 一致是怎麼來的？"
         "這週先回查第一項，也就是八株分相和 HP 標記的流程。第 2 頁用圖講這個流程，第 3 頁放上週那棵樹，對照看。"
         "第二項，從演化角度重看模擬參數，例如每個 SNV 各一半機率落在 HP1 或 HP2，還沒開始。"
         "第三項，探索驗證方式，也還沒開始。"
         "另外，haploclone 的新實驗在 11-24 暫停，這週沒有做。")
print(len(NOTES))
write_page("outline", page("outline", TITLE, s, notes=NOTES))
