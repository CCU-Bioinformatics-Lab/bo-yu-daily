#!/usr/bin/env python3
"""Side by side: last week's 8-clone reference tree (cells mode, exactly report/2026_11_18_slides/gen_ref.py
clone_tree, as on the 11-18 ref-check page) and this week's single-cell-only tree (plan A v2, README section 12),
drawn in the same language and colors (G A B green, E F purple, C D gold, H gray).

Sources: right panel from lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/tables/planA_v2_branches.tsv and
README section 12 (branch sizes, site counts, post-hoc composition vs the 11-07 cell groups).

Usage:
  python3 tools/plot_hg008_sc_vs_ref_tree.py OUT.png [v2]   (v2 = tree from the second arrangement rules, section 15)
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "report/2026_11_18_slides"))
sys.path.insert(0, str(ROOT / "tools"))
from slidekit import S, svg_markup  # noqa: E402
from gen_ref import clone_tree  # noqa: E402
from plot_hg008_sc_independent_tree import FONTS, HEX  # noqa: E402

GAB, EF, CD, H = "c1", "c2", "c3", "line2"
SCALE = 0.95


def sized(s, label):
    raw = svg_markup(s, label)
    w, h = round(s.w * SCALE), round(s.h * SCALE)
    return re.sub(r'style="width:\d+px; height:\d+px"', f'style="width:{w}px; height:{h}px"', raw, count=1)


def ref_panel():
    s = S("ref-cells", 800, 400)
    clone_tree(s, 0, "cells")
    return s


def sc_panel():
    s = S("sc-cells", 1060, 590)
    r = 34

    def group(x, y, n, tint, dashed=False, rad=r):
        if tint:
            s.circle(x, y, rad, tint, None, op=0.16)
        s.circle(x, y, rad, None if tint else "paper", "cellline", 2.2, dash=dashed)
        k = min(7, max(3, round(n / 9))) if rad >= 30 else 3
        sc = 1 if rad >= 30 else 0.7
        for px, py in HEX[:k]:
            s.circle(x + px * sc, y + py * sc, 10 * sc, "on", "cellline", 1.4)

    def arrow(p, q, col, n, left=False):
        (x1, y1), (x2, y2) = p, q
        s.arrow(x1, y1, x2, y2, c=col, sw=4, head=11)
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        tcol = "mute" if col in (H, "ink2") else col
        if left:
            s.star(mx - 30, my, 9, col)
            s.text(mx - 46, my + 7, f"+{n} 個位置", "b", "end", tcol)
        else:
            s.star(mx + 22, my, 9, col)
            s.text(mx + 38, my + 7, f"+{n} 個位置", "b", "start", tcol)

    def left_label(x, y, n, last, col):
        s.text(x - 48, y - 4, f"{n} 顆細胞", "h", "end")
        s.text(x - 48, y + 22, f"上週：{last}", "s", "end", col)

    root, g4, g1 = (360, 44), (180, 142), (560, 142)
    g2, g10, g84 = (460, 260), (460, 370), (460, 480)
    g5, g8 = (700, 260), (900, 260)

    s.circle(*root, r, "paper", "cellline", 2.2)
    s.text(root[0] - 48, root[1] - 4, "119 顆細胞", "h", "end")
    s.text(root[0] - 48, root[1] + 22, "全部", "s", "end", "ink2")
    s.text(root[0] + 48, root[1] - 4, "12 群合併，涵蓋全部細胞", "s", "start", "ink2")
    s.text(root[0] + 48, root[1] + 20, "656 個位置", "b", "start", "ink2")

    arrow((root[0] - 26, root[1] + 24), (g4[0] + 18, g4[1] - 31), GAB, 181, left=True)
    group(*g4, 47, GAB)
    s.text(g4[0] - 48, g4[1] + 7, "47 顆細胞", "h", "end")
    s.text(g4[0], g4[1] + 60, "上週：G A B 45、C D 2", "s", "middle", GAB)

    arrow((root[0] + 26, root[1] + 24), (g1[0] - 18, g1[1] - 31), "ink2", 643)
    group(*g1, 74, None)
    s.text(g1[0] + 48, g1[1] - 4, "74 顆細胞", "h", "start")
    s.text(g1[0] + 48, g1[1] + 22, "上週：H 8、E F 31、C D 16、G A B 19", "s", "start", "mute")

    arrow((g1[0] - 20, g1[1] + 28), (g2[0] + 14, g2[1] - 32), EF, 523, left=True)
    group(*g2, 32, EF)
    left_label(*g2, 32, "E F 31、C D 1", EF)
    arrow((g2[0], g2[1] + r), (g10[0], g10[1] - r), EF, 60)
    group(*g10, 16, EF)
    left_label(*g10, 16, "E F 16", EF)
    arrow((g10[0], g10[1] + r), (g84[0], g84[1] - r), EF, 6)
    group(*g84, 11, EF)
    left_label(*g84, 11, "E F 11", EF)

    for (x, y), n, spec, lines, col in ((g5, 15, 164, ["上週：G A B 14、E F 1"], GAB),
                                        (g8, 12, 106, ["上週：H 8、G A B 2、", "E F 1、C D 1"], H)):
        s.arrow(g1[0] + 20, g1[1] + 28, x - 16, y - 32, c=col, sw=4, head=11)
        group(x, y, n, col)
        s.text(x, y + 62, f"{n} 顆細胞", "h", "middle")
        s.text(x, y + 88, f"+{spec} 個位置", "s", "middle", "ink2")
        for i, t in enumerate(lines):
            s.text(x, y + 114 + 24 * i, t, "s", "middle", "mute" if col == H else col)

    cx, cy = 640, 440
    s.text(cx, cy, "沒收進樹（和樹上的枝衝突）", "b", "start", "ink")
    group(cx + 18, cy + 40, 16, CD, dashed=True, rad=17)
    s.text(cx + 46, cy + 46, "16 顆 +118 個位置＝上週 C D 16 顆", "s", "start", CD)
    group(cx + 18, cy + 84, 44, None, dashed=True, rad=17)
    s.text(cx + 46, cy + 90, "44 顆 +5 個位置≈上週 48 顆那層", "s", "start", "ink2")
    s.text(cx, cy + 128, "另 184 枝衝突（180 枝集中在一條染色體）", "s", "start", "mute")
    return s


def sc_panel_v2():
    """Tree from the second arrangement rules (README section 14-15)."""
    s = S("sc-cells-v2", 1060, 690)
    r = 34

    def group(x, y, n, tint, dashed=False, rad=r):
        if tint:
            s.circle(x, y, rad, tint, None, op=0.16)
        s.circle(x, y, rad, None if tint else "paper", "cellline", 2.2, dash=dashed)
        k = min(7, max(3, round(n / 9))) if rad >= 30 else 3
        sc = 1 if rad >= 30 else 0.7
        for px, py in HEX[:k]:
            s.circle(x + px * sc, y + py * sc, 10 * sc, "on", "cellline", 1.4)

    def arrow(p, q, col, n, left=False):
        (x1, y1), (x2, y2) = p, q
        s.arrow(x1, y1, x2, y2, c=col, sw=4, head=11)
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        tcol = "mute" if col in (H, "ink2") else col
        if left:
            s.star(mx - 30, my, 9, col)
            s.text(mx - 46, my + 7, f"+{n} 個位置", "b", "end", tcol)
        else:
            s.star(mx + 22, my, 9, col)
            s.text(mx + 38, my + 7, f"+{n} 個位置", "b", "start", tcol)

    def label(x, y, n, last, col, side="left"):
        if side == "left":
            s.text(x - 48, y - 4, f"{n} 顆細胞", "h", "end")
            s.text(x - 48, y + 22, f"上週：{last}", "s", "end", col)
        else:
            s.text(x + 48, y - 4, f"{n} 顆細胞", "h", "start")
            s.text(x + 48, y + 22, f"上週：{last}", "s", "start", col)

    root, g15 = (360, 44), (560, 142)
    g3, g10, g84 = (420, 262), (760, 262), (760, 372)
    g4, g35, g112, g6 = (300, 420), (300, 525), (300, 630), (560, 420)
    s.circle(*root, r, "paper", "cellline", 2.2)
    s.text(root[0] - 48, root[1] - 4, "119 顆細胞", "h", "end")
    s.text(root[0] - 48, root[1] + 22, "全部", "s", "end", "ink2")

    arrow((root[0] + 26, root[1] + 24), (g15[0] - 18, g15[1] - 31), GAB, 76)
    group(*g15, 111, GAB)
    s.text(g15[0] + 48, g15[1] - 4, "111 顆細胞", "h", "start")
    s.text(g15[0] + 48, g15[1] + 22, "上週：G A B 63、E F 32、C D 16", "s", "start", GAB)

    arrow((g15[0] - 22, g15[1] + 27), (g3[0] + 14, g3[1] - 32), "ink2", 656, left=True)
    group(*g3, 82, None)
    s.text(g3[0] - 48, g3[1] - 4, "82 顆細胞", "h", "end")
    s.text(g3[0] - 48, g3[1] + 22, "上週：G A B 53、C D 15、E F 7、H 7", "s", "end", "mute")
    s.text(g3[0] - 48, g3[1] + 46, "71% 位置在 chr10、chrX", "s", "end", "mut")

    arrow((g15[0] + 22, g15[1] + 27), (g10[0] - 14, g10[1] - 32), EF, 60)
    group(*g10, 16, EF)
    label(*g10, 16, "E F 16", EF, "right")
    arrow((g10[0], g10[1] + r), (g84[0], g84[1] - r), EF, 6)
    group(*g84, 11, EF)
    label(*g84, 11, "E F 11", EF, "right")

    arrow((g3[0] - 20, g3[1] + 28), (g4[0] + 14, g4[1] - 32), GAB, 181, left=True)
    group(*g4, 47, GAB)
    label(*g4, 47, "G A B 45、C D 2", GAB)
    arrow((g4[0], g4[1] + r), (g35[0], g35[1] - r), GAB, 10)
    group(*g35, 29, GAB)
    label(*g35, 29, "G A B 28、E F 1", GAB)
    arrow((g35[0], g35[1] + r), (g112[0], g112[1] - r), GAB, 6)
    group(*g112, 13, GAB)
    label(*g112, 13, "G A B 12、E F 1", GAB)

    arrow((g3[0] + 20, g3[1] + 28), (g6[0] - 14, g6[1] - 32), CD, 118)
    group(*g6, 16, CD)
    label(*g6, 16, "C D 16", CD, "right")

    cx, cy = 640, 500
    s.text(cx, cy, "沒收進樹", "b", "start", "ink")
    rows = [(EF, "32 顆 +523（E F 31）：和 82 顆衝突"),
            (GAB, "15 顆 +164（G A B 14）：和 82 顆衝突"),
            (H, "12 顆 +106（含 H 8）：81% 在 chr6、7"),
            (None, "74 顆 +643：chr2、chr10 丟失標記"),
            (None, "另 178 枝：拷貝數標記或衝突")]
    for i, (col, t) in enumerate(rows):
        y = cy + 34 + i * 30
        if col:
            s.circle(cx + 10, y - 6, 9, col, None, op=0.3)
        s.circle(cx + 10, y - 6, 9, None, "cellline", 1.6, dash=True)
        s.text(cx + 28, y, t, "s", "start", "ink2" if col else "mute")
    return s


def main():
    out = Path(sys.argv[1]).resolve()
    v2 = len(sys.argv) > 2 and sys.argv[2] == "v2"
    left = sized(ref_panel(), "8 株參考樹")
    right = sized(sc_panel_v2() if v2 else sc_panel(), "單細胞獨立建樹")
    title = ("改排樹規則後：找回 111 層和 C D，但 E F、H 被擠出樹" if v2
             else "單細胞樹多出 E F 一枝；48 顆那層和 H 的位置，兩棵樹不同")
    rtitle = "這次：只用 119 顆單細胞建樹（排樹規則第二版）" if v2 else "這次：只用 119 顆單細胞建樹（方案 A 第二版）"
    sect = "§15" if v2 else "§12"
    head = "font-size:28px; font-weight:700; color:#1F2A37"
    sub = "font-size:22px; color:#46574F"
    html = f"""<html><head><meta charset="utf-8"><link rel="stylesheet" href="{FONTS}">
<style>body{{margin:0}} p,h2{{margin:0}}</style></head><body>
<section style="position:relative; width:1920px; height:1080px; box-sizing:border-box; background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; gap:14px; padding:64px 64px 120px">
<p style="font-size:24px; font-weight:700; letter-spacing:2px; color:#2C5F9E">結果：HG008 單細胞獨立建樹 vs 8 株參考樹</p>
<h2 style="font-family:'Noto Serif TC', Georgia, serif; font-size:46px; font-weight:700; line-height:1.18">{title}</h2>
<div style="display:flex; flex-direction:row; gap:40px; align-items:flex-start; margin-top:12px">
<div style="display:flex; flex-direction:column; gap:8px">
<p style="{head}">上週：8 株建樹，再把單細胞放回去</p>
<p style="{sub}">+N 個 SNV＝8 株的分支突變</p>
{left}
</div>
<div style="display:flex; flex-direction:column; gap:8px">
<p style="{head}">{rtitle}</p>
<p style="{sub}">+N 個位置＝同一組細胞都有的位置；顏色＝事後對到上週哪一群</p>
{right}
</div></div>
<div style="position:absolute; left:64px; right:64px; bottom:48px; display:flex; justify-content:space-between">
<p style="font-size:22px; color:#5A6A62">左：report/2026_11_18_slides ref-check 頁原圖　右：lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree {sect}</p>
<p style="font-size:22px; color:#5A6A62">2026-11-22</p>
</div></section></body></html>"""
    shot = Path.home() / "snap/firefox/common/shot"
    page = shot / f"{out.stem}.html"
    page.write_text(html, encoding="utf-8")
    prof = shot / "prof_sc_tree"
    prof.mkdir(parents=True, exist_ok=True)
    png = shot / f"{out.stem}.png"
    subprocess.run(["timeout", "90", "firefox", "--headless", "--no-remote", "--profile", str(prof),
                    "--window-size=1920,1080", "--screenshot", str(png), f"file://{page}"], capture_output=True)
    shutil.copy(png, out)
    print(out)


if __name__ == "__main__":
    main()
