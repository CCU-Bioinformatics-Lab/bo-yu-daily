"""Draw the AI memory architecture of main_work (state 2026-11-09), icon-first.

Run: python3 gen_memory_architecture.py  ->  memory_architecture.png (same dir)
GROUPS must match ~/.claude/projects/-bip8-disk-boyu114-main-work/memory/
(count per group; how many are feedback; how many are history only).
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import (Circle, Ellipse, FancyArrowPatch, FancyBboxPatch,
                                Polygon, Rectangle)

for f in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
          "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"):
    if Path(f).exists():
        font_manager.fontManager.addfont(f)
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]

BG = "#f6f7f9"
INK = "#1f2937"
GRAY = "#6b7280"
LGRAY = "#d1d5db"
BLUE, BLUE_BG = "#3b5bdb", "#e3e9fb"
PURPLE, PURPLE_BG = "#6741d9", "#ece6fb"
GREEN, GREEN_BG = "#2b8a3e", "#dff1e4"
ORANGE, ORANGE_BG = "#e8590c", "#fff0e0"
RED, RED_BG = "#c92a2a", "#fde6e6"

# (short label, total, feedback, history-only, color)
GROUPS = [
    ("排除", 5, 1, 1, "#c2255c"),
    ("焦點", 6, 0, 0, "#1971c2"),
    ("模擬器", 5, 3, 0, "#e67700"),
    ("樹重建", 3, 0, 1, "#2f9e44"),
    ("工作方式", 7, 7, 0, PURPLE),
]

ax = None


def T(x, y, s, size=15, color=INK, **kw):
    kw.setdefault("ha", "center")
    kw.setdefault("va", "center")
    ax.text(x, y, s, fontsize=size, color=color, **kw)


def rbox(x, y, w, h, ec, fc, lw=2.4, r=1.6, ls="-", z=1):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                ec=ec, fc=fc, lw=lw, ls=ls, zorder=z))


def arrow(p0, p1, color, lw=3, rad=0.0, ls="-", z=2):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=26, color=color,
                                 lw=lw, ls=ls, connectionstyle=f"arc3,rad={rad}", zorder=z))


# ---------------- icons ----------------
def doc(cx, cy, w, h, ec, fc, nlines=4):
    x0, y0, f = cx - w / 2, cy - h / 2, w * 0.28
    ax.add_patch(Polygon([(x0, y0), (x0 + w, y0), (x0 + w, y0 + h - f), (x0 + w - f, y0 + h),
                          (x0, y0 + h)], closed=True, ec=ec, fc=fc, lw=2.6, zorder=3))
    ax.add_patch(Polygon([(x0 + w - f, y0 + h), (x0 + w - f, y0 + h - f), (x0 + w, y0 + h - f)],
                         closed=True, ec=ec, fc=ec, lw=1.5, zorder=4))
    for i in range(nlines):
        yy = y0 + h * 0.7 - i * h * 0.15
        ax.plot([x0 + w * 0.18, x0 + w * (0.82 if i < nlines - 1 else 0.55)], [yy, yy],
                color=ec, lw=2.4, zorder=4, solid_capstyle="round")


def table(cx, cy, w, h, ec, fc, rows=5):
    x0, y0 = cx - w / 2, cy - h / 2
    rbox(x0, y0, w, h, ec, fc, lw=2.6, r=1.0, z=3)
    for i in range(1, rows):
        yy = y0 + h * i / rows
        ax.plot([x0, x0 + w], [yy, yy], color=ec, lw=1.6, zorder=4)
    ax.plot([x0 + w * 0.3] * 2, [y0, y0 + h], color=ec, lw=1.6, zorder=4)


def person(cx, cy, s, color):
    ax.add_patch(Circle((cx, cy + s * 0.55), s * 0.38, fc=color, ec="none", zorder=5))
    ax.add_patch(Ellipse((cx, cy - s * 0.35), s * 1.25, s * 0.95, fc=color, ec="none", zorder=5))


def meeting(cx, cy):
    ax.add_patch(Circle((cx, cy), 13, fc=ORANGE_BG, ec=ORANGE, lw=2.6, zorder=2))
    ax.add_patch(Ellipse((cx, cy - 2.5), 13, 5.5, fc="white", ec=ORANGE, lw=2.2, zorder=4))
    for dx, dy in [(-6.5, 2.5), (0, 4.5), (6.5, 2.5)]:
        person(cx + dx, cy + dy, 2.8, ORANGE)


def chat(cx, cy):
    ax.add_patch(Circle((cx, cy), 13, fc=PURPLE_BG, ec=PURPLE, lw=2.6, zorder=2))
    rbox(cx - 9, cy - 1, 11, 7, PURPLE, "white", lw=2.2, r=1.5, z=4)
    ax.add_patch(Polygon([(cx - 6.5, cy - 1), (cx - 7.5, cy - 4), (cx - 4, cy - 1)],
                         fc="white", ec=PURPLE, lw=2.0, zorder=4))
    rbox(cx - 1.5, cy - 7, 10.5, 6.5, PURPLE, PURPLE, lw=2.2, r=1.5, z=5)
    ax.add_patch(Polygon([(cx + 6, cy - 7), (cx + 7.5, cy - 9.8), (cx + 3.5, cy - 7)],
                         fc=PURPLE, ec=PURPLE, lw=1.5, zorder=5))
    for k in range(3):
        ax.add_patch(Circle((cx - 6 + k * 2.6, cy + 2.6), 0.6, fc=PURPLE, zorder=6))
        ax.add_patch(Circle((cx + 1.2 + k * 2.6, cy - 3.8), 0.6, fc="white", zorder=6))


def robot(cx, cy):
    rbox(cx - 9, cy - 7, 18, 14, INK, "#e5e7eb", lw=2.8, r=3, z=3)
    ax.plot([cx, cx], [cy + 7, cy + 10.5], color=INK, lw=2.8, zorder=3)
    ax.add_patch(Circle((cx, cy + 11.3), 1.3, fc=RED, ec=INK, lw=2, zorder=4))
    for dx in (-4, 4):
        ax.add_patch(Circle((cx + dx, cy + 1.5), 2.0, fc="white", ec=INK, lw=2.2, zorder=4))
        ax.add_patch(Circle((cx + dx, cy + 1.5), 0.9, fc=INK, zorder=5))
    ax.plot([cx - 3.5, cx + 3.5], [cy - 3.6, cy - 3.6], color=INK, lw=2.6, zorder=4,
            solid_capstyle="round")
    for dx in (-10.3, 10.3):
        rbox(cx + dx - 1.3, cy - 2.5, 2.6, 5, INK, INK, lw=1, r=0.6, z=2)


def git_icon(cx, cy, color, crossed=False, s=1.0):
    for (x, y) in [(-1.6, -2.4), (-1.6, 2.4), (1.8, 0.6)]:
        ax.add_patch(Circle((cx + x * s, cy + y * s), 0.95 * s, fc="white", ec=color, lw=2.2, zorder=6))
    ax.plot([cx - 1.6 * s] * 2, [cy - 1.45 * s, cy + 1.45 * s], color=color, lw=2.2, zorder=5)
    ax.plot([cx - 1.6 * s, cx + 1.8 * s], [cy - 1.0 * s, cy - 0.35 * s], color=color, lw=2.2, zorder=5)
    if crossed:
        ax.plot([cx - 3.6 * s, cx + 3.6 * s], [cy - 3.6 * s, cy + 3.6 * s], color=RED, lw=3, zorder=7)


def globe(cx, cy, r, color):
    ax.add_patch(Circle((cx, cy), r, fc="white", ec=color, lw=2.2, zorder=6))
    ax.add_patch(Ellipse((cx, cy), r, 2 * r, fc="none", ec=color, lw=1.6, zorder=7))
    ax.plot([cx - r, cx + r], [cy, cy], color=color, lw=1.6, zorder=7)


def house(cx, cy, s, color):
    ax.add_patch(Polygon([(cx - s, cy), (cx, cy + s), (cx + s, cy)], fc=color, ec=color, zorder=6))
    ax.add_patch(Rectangle((cx - s * 0.7, cy - s * 0.9), s * 1.4, s * 0.9, fc=color, ec=color, zorder=6))
    ax.add_patch(Rectangle((cx - s * 0.18, cy - s * 0.9), s * 0.36, s * 0.5, fc="white", ec="none", zorder=7))


def card(x, y, w, h, color, filled, history):
    if history:
        rbox(x, y, w, h, LGRAY, "white", lw=2, r=0.7, ls=(0, (2, 1.5)), z=4)
        ax.plot([x + w * 0.2, x + w * 0.8], [y + h * 0.55, y + h * 0.55], color=LGRAY, lw=2, zorder=5)
        return
    rbox(x, y, w, h, color, color if filled else "white", lw=2, r=0.7, z=4)
    lc = "white" if filled else color
    ax.plot([x + w * 0.2, x + w * 0.8], [y + h * 0.62, y + h * 0.62], color=lc, lw=2, zorder=5)
    ax.plot([x + w * 0.2, x + w * 0.6], [y + h * 0.36, y + h * 0.36], color=lc, lw=2, zorder=5)


def folder(cx, cy, w, h, ec, fc):
    x0, y0 = cx - w / 2, cy - h / 2
    ax.add_patch(Polygon([(x0, y0), (x0 + w, y0), (x0 + w, y0 + h * 0.85), (x0 + w * 0.45, y0 + h * 0.85),
                          (x0 + w * 0.35, y0 + h), (x0, y0 + h)], closed=True, ec=ec, fc=fc, lw=2.4, zorder=3))


def main():
    global ax
    fig = plt.figure(figsize=(20, 13), dpi=136, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 200)
    ax.set_ylim(0, 130)
    ax.set_aspect("equal")
    ax.axis("off")

    # ---- sources ----
    meeting(16, 100)
    T(16, 81, "週會", 18, ORANGE, weight="bold")
    chat(16, 34)
    T(16, 15, "對話中的糾正", 16, PURPLE, weight="bold")

    # ---- CLAUDE.md ----
    doc(52, 100, 19, 25, BLUE, BLUE_BG, nlines=5)
    T(52, 82, "CLAUDE.md", 18, BLUE, weight="bold")
    git_icon(66, 110, BLUE)
    globe(66, 101, 2.6, BLUE)
    T(69.6, 101, "公開", 11.5, BLUE, ha="left")
    arrow((30, 100), (41, 100), ORANGE)

    # ---- MEMORY.md ----
    table(52, 34, 18, 20, PURPLE, "white")
    T(52, 19, "MEMORY.md", 17, PURPLE, weight="bold")
    T(52, 14.5, "索引", 13, GRAY)
    arrow((30, 34), (42, 34), PURPLE)

    # ---- AI ----
    robot(92, 67)
    T(92, 52.5, "Claude", 16, INK, weight="bold")
    arrow((58, 87), (82, 73), BLUE, lw=3.4)
    arrow((62, 40), (82, 60), PURPLE, lw=3.4)
    T(69, 67, "每次\n開場\n自動讀", 13, INK, linespacing=1.2)

    # ---- memory cards ----
    px, py, pw, ph = 112, 12, 54, 56
    rbox(px, py, pw, ph, PURPLE, PURPLE_BG, lw=2.6, r=2.2)
    house(px + 4, py + ph - 5, 2.2, PURPLE)
    git_icon(px + 11, py + ph - 4.6, PURPLE, crossed=True, s=0.9)
    T(px + 15.5, py + ph - 4.6, "本機", 11.5, PURPLE, ha="left")
    T(px + pw - 2.5, py + ph - 4.6, "26", 22, PURPLE, ha="right", weight="bold")
    cw, chh, gx = 7.2, 4.3, px + 3.5
    colw = (pw - 7) / len(GROUPS)
    for gi, (label, n, nf, nh, color) in enumerate(GROUPS):
        cx = gx + gi * colw + (colw - cw) / 2
        kinds = ["h"] * nh + ["f"] * nf + ["p"] * (n - nf - nh)
        kinds = [k for k in kinds if k == "f"] + [k for k in kinds if k == "p"] + [k for k in kinds if k == "h"]
        for i, k in enumerate(kinds):
            card(cx, py + ph - 14 - i * (chh + 1.2), cw, chh, color, k == "f", k == "h")
        T(cx + cw / 2, py + 2.8, label, 12.5, color, weight="bold")
    arrow((101, 62), (112, 58), PURPLE, lw=2.6, ls=(0, (4, 2.5)))
    T(107, 55.8, "需要時讀", 12, PURPLE)

    # legend for cards
    card(px, py - 0.5 - 6, 4.5, 3.4, PURPLE, True, False)
    T(px + 5.5, py - 4.8, "工作方式的指示", 11.5, INK, ha="left")
    card(px + 22, py - 0.5 - 6, 4.5, 3.4, PURPLE, False, False)
    T(px + 27.5, py - 4.8, "專案現況", 11.5, INK, ha="left")
    card(px + 39, py - 0.5 - 6, 4.5, 3.4, PURPLE, False, True)
    T(px + 44.5, py - 4.8, "歷史", 11.5, GRAY, ha="left")

    # ---- upgrade arrow memory -> CLAUDE.md, with conflict mark ----
    arrow((128, 68), (62.5, 95), RED, lw=3.2, rad=0.2)
    T(121, 79, "升級", 15, RED, weight="bold")
    ax.add_patch(Polygon([(99, 85), (103, 89), (99, 93), (95, 89)],
                         fc=RED_BG, ec=RED, lw=2.4, zorder=6))
    T(99, 89, "?", 18, RED, weight="bold", zorder=7)
    T(105, 89.5, "衝突時誰優先：未寫明", 12.5, RED, ha="left")

    # ---- repo fact sources ----
    rbox(173, 6, 24, 118, GREEN, GREEN_BG, lw=2.6, r=2.2)
    labels = ["會議", "模擬器決定", "實驗", "論文", "資料路徑", "樹重建"]
    for i, lab in enumerate(labels):
        y = 108 - i * 18
        folder(185, y, 13, 9.5, GREEN, "white")
        T(185, y - 7.6, lab, 12, INK)
    T(185, 119.5, "repo 事實來源", 13, GREEN, weight="bold")
    arrow((70, 106), (173, 106), GREEN, lw=2.6, ls=(0, (4, 2.5)), z=1)
    arrow((166, 40), (173, 40), GREEN, lw=2.6, ls=(0, (4, 2.5)))
    T(150, 108.5, "指路", 12.5, GREEN)

    out = Path(__file__).with_name("memory_architecture.png")
    fig.savefig(out, facecolor=BG)
    print(out)


if __name__ == "__main__":
    main()
