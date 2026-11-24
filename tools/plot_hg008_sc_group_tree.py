#!/usr/bin/env python3
"""Draw the plan-A v2 single-cell tree (site groups arranged by README section 11) in the 11-18 deck's tree style
(report/2026_11_18_slides/gen_ref.py clone_tree): circle = one group of cells, "+N 個位置" = the branch's sites.

Source: lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/tables/planA_v2_branches.tsv (tree + conflicts).
Colors and "上週" lines = post-hoc comparison with the 11-07 cell groups (H, G A B, E F, C D), not tree input.

Usage:
  python3 tools/plot_hg008_sc_group_tree.py OUT.png
"""
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "report/2026_11_18_slides"))
sys.path.insert(0, str(ROOT / "tools"))
from slidekit import S, svg_markup  # noqa: E402
from plot_hg008_sc_independent_tree import FONTS, HEX  # noqa: E402

GAB, EF, CD, H = "c1", "c2", "c3", "line2"


def draw():
    s = S("sc-group-tree", 1200, 600)
    r, rr = 34, 26

    def group(x, y, n, tint, rad, dashed=False):
        if tint:
            s.circle(x, y, rad, tint, None, op=0.16)
        s.circle(x, y, rad, None if tint else "paper", "cellline", 2.2, dash=dashed)
        k = min(7, max(3, round(n / 9))) if rad >= 30 else 3
        sc = 1 if rad >= 30 else 0.7
        for px, py in HEX[:k]:
            s.circle(x + px * sc, y + py * sc, 10 * sc, "on", "cellline", 1.4)

    def kid(x, y, n, spec, last, col):
        group(x, y, n, col, rr)
        s.text(x + 36, y - 4, f"{n} 顆", "b", "start")
        s.text(x + 36, y + 22, f"+{spec} 個位置", "s", "start", "ink2")
        s.text(x + 36, y + 48, f"上週：{last}", "s", "start", col if col else "mute")

    # root = 119 cells; G3 (12 groups merged, carriers = all 119) are the root's own sites
    root, g4, g1 = (330, 44), (190, 160), (520, 160)
    s.circle(*root, r, "paper", "cellline", 2.2)
    s.text(root[0] - 48, root[1] - 4, "119 顆細胞", "h", "end")
    s.text(root[0] - 48, root[1] + 22, "全部", "s", "end", "ink2")
    s.text(root[0] + 48, root[1] - 4, "+656 個位置", "b", "start", "ink2")
    s.text(root[0] + 48, root[1] + 22, "12 群合併後，帶者是全部 119 顆", "s", "start", "ink2")

    s.arrow(root[0] - 26, root[1] + 24, g4[0] + 18, g4[1] - 31, c=GAB, sw=4, head=11)
    group(*g4, 47, GAB, r)
    s.text(g4[0] - 48, g4[1] - 4, "47 顆細胞", "h", "end")
    s.text(g4[0] - 48, g4[1] + 22, "+181 個位置", "s", "end", "ink2")
    s.text(g4[0], g4[1] + 62, "上週：G A B 45、C D 2", "s", "middle", GAB)

    s.arrow(root[0] + 26, root[1] + 24, g1[0] - 18, g1[1] - 31, c="ink2", sw=4, head=11)
    group(*g1, 74, None, r)
    s.text(g1[0] + 48, g1[1] - 4, "74 顆細胞  +643 個位置", "h", "start")
    s.text(g1[0] + 48, g1[1] + 22, "上週：H 8、E F 31、C D 16、G A B 19", "s", "start", "mute")

    kids = [(420, 300, 32, 523, "E F 31、C D 1", EF), (650, 300, 15, 164, "G A B 14、E F 1", GAB),
            (880, 300, 12, 106, "H 8、G A B 2、E F 1、C D 1", H)]
    for x, y, n, spec, last, col in kids:
        s.arrow(g1[0], g1[1] + r, x, y - rr - 4, c="line2", sw=3, head=10)
        kid(x, y, n, spec, last, col)
    s.arrow(420, 300 + rr, 420, 400 - rr - 4, c=EF, sw=3, head=10)
    kid(420, 400, 16, 60, "E F 16", EF)
    s.arrow(420, 400 + rr, 420, 500 - rr - 4, c=EF, sw=3, head=10)
    kid(420, 500, 11, 6, "E F 11", EF)

    # not in the tree (conflicts), right column
    cx, cy = 700, 400
    s.text(cx, cy, "沒收進樹（和樹上的枝衝突）", "b", "start", "ink")
    group(cx + 20, cy + 46, 16, CD, 18, dashed=True)
    s.text(cx + 48, cy + 42, "16 顆 +118 個位置＝上週 C D 16 顆", "s", "start", CD)
    s.text(cx + 48, cy + 66, "和 47 顆那枝衝突", "s", "start", "mute")
    group(cx + 20, cy + 112, 44, None, 18, dashed=True)
    s.text(cx + 48, cy + 108, "44 顆 +5 個位置≈上週 48 顆那層", "s", "start", "ink2")
    s.text(cx + 48, cy + 132, "和 32、16、12 顆那三枝衝突", "s", "start", "mute")
    s.text(cx, cy + 172, "另 184 枝衝突，其中 180 枝的位置集中在一條染色體", "s", "start", "mute")

    # legend (bottom left)
    lx, ly = 0, 430
    s.text(lx, ly, "每個圓＝一群細胞（同一組細胞都有的位置群）", "s", "start", "ink2")
    s.text(lx, ly + 26, "+N 個位置＝這一枝的位置數", "s", "start", "ink2")
    s.circle(lx + 12, ly + 52, 11, None, "cellline", 2, dash=True)
    s.text(lx + 30, ly + 58, "沒收進樹", "s", "start", "ink2")
    s.text(lx, ly + 92, "顏色、「上週」＝事後對照", "s", "start", "mute")
    s.text(lx, ly + 116, "（不是建樹的輸入）", "s", "start", "mute")
    return s


def main():
    out = Path(sys.argv[1]).resolve()
    svg = svg_markup(draw(), "HG008 單細胞位置群排成的樹")
    html = f"""<html><head><meta charset="utf-8"><link rel="stylesheet" href="{FONTS}">
<style>body{{margin:0}} p,h2{{margin:0}}</style></head><body>
<section style="position:relative; width:1920px; height:1080px; box-sizing:border-box; background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; gap:18px; padding:88px 128px 150px">
<p style="font-size:24px; font-weight:700; letter-spacing:2px; color:#2C5F9E">結果：HG008 單細胞獨立建樹（方案 A 第二版）</p>
<h2 style="font-family:'Noto Serif TC', Georgia, serif; font-size:50px; font-weight:700; line-height:1.18">位置群排成樹：E F 群自成一枝，但 C D 16 顆因衝突沒收進樹</h2>
{svg}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">2026-11-22 lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree</p>
<p style="font-size:24px; color:#5A6A62">212 群 → 194 枝 → 收進樹 8 枝</p>
</div></section></body></html>"""
    shot = Path.home() / "snap/firefox/common/shot"
    page = shot / "sc_group_tree.html"
    page.write_text(html, encoding="utf-8")
    prof = shot / "prof_sc_tree"
    prof.mkdir(parents=True, exist_ok=True)
    png = shot / "sc_group_tree.png"
    subprocess.run(["timeout", "90", "firefox", "--headless", "--no-remote", "--profile", str(prof),
                    "--window-size=1920,1080", "--screenshot", str(png), f"file://{page}"], capture_output=True)
    shutil.copy(png, out)
    print(out)


if __name__ == "__main__":
    main()
