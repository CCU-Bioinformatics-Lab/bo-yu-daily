#!/usr/bin/env python3
"""Draw the first-round single-cell-only HG008 tree in the 11-18 deck's tree style (ref-tree / ref-check pages:
report/2026_11_18_slides/gen_ref.py clone_tree): circle = one group of cells, arrow = branch, "+N" = sites only
this group's cells carry.

Source: lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/tables/clades.tsv (bootstrap >= 0.9 clades, specific
sites) and README section 3 (post-hoc mapping to the 11-07 cell groups, used only for color).

Usage:
  python3 tools/plot_hg008_sc_independent_tree.py OUT.png
Writes OUT.png (1920 x 1080 slide-size screenshot via snap Firefox) and OUT.html.
"""
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "report/2026_11_18_slides"))
from slidekit import S, svg_markup  # noqa: E402

FONTS = ("https://fonts.googleapis.com/css2?family=Noto+Sans+TC:wght@400;500;700"
         "&family=Noto+Serif+TC:wght@600;700&family=JetBrains+Mono:wght@400;600&display=swap")
HEX = [(0, 0), (-20, 0), (20, 0), (-10, -17), (10, -17), (-10, 17), (10, 17)]
GAB, EF, H = "c1", "c2", "line2"     # 11-18 colors: G A B green, E F purple, H gray


def draw():
    s = S("sc-tree", 1200, 600)
    r = 34

    def cells(x, y, n, rr):
        k = n if n < 3 else (min(7, max(3, round(n / 9))) if rr >= 30 else 3)
        sc = 1 if rr >= 30 else 0.7
        for px, py in HEX[:k]:
            s.circle(x + px * sc, y + py * sc, 10 * sc, "on", "cellline", 1.4)

    def group(x, y, n, tint, rr=r, dashed=False):
        if tint:
            s.circle(x, y, rr, tint, None, op=0.16)
        s.circle(x, y, rr, None if tint else "paper", "cellline", 2.2, dash=dashed)
        cells(x, y, n, rr)

    # root: all 119 cells
    root, out2, k1 = (360, 44), (180, 142), (560, 142)
    s.circle(*root, r, "paper", "cellline", 2.2)
    s.text(root[0] - 48, root[1] - 4, "119 顆細胞", "h", "end")
    s.text(root[0] - 48, root[1] + 22, "全部", "s", "end", "ink2")
    s.text(root[0] + 48, root[1] - 10, "117–119 顆都有的位置", "s", "start", "ink2")
    s.text(root[0] + 48, root[1] + 14, "沒用來建樹", "s", "start", "ink2")

    # left: 2 cells outside K1 (no supported clade of their own)
    s.arrow(root[0] - 26, root[1] + 24, out2[0] + 18, out2[1] - 31, c="line2", sw=4, head=11)
    group(*out2, 2, None, dashed=True)
    s.text(out2[0] - 48, out2[1] - 4, "2 顆細胞", "h", "end")
    s.text(out2[0] - 48, out2[1] + 22, "SC85、SC103", "s", "end", "ink2")

    # right: K1, 117 cells
    s.arrow(root[0] + 26, root[1] + 24, k1[0] - 18, k1[1] - 31, c="ink2", sw=4, head=11)
    s.text(572, 98, "+13,273 個位置", "b", "start", "ink2")
    group(*k1, 117, None)
    s.text(k1[0] - 48, k1[1] - 4, "117 顆細胞", "h", "end")
    s.text(k1[0] - 48, k1[1] + 22, "含 H 群 8 顆中的 7 顆", "s", "end", "ink2")
    s.text(k1[0] + 48, k1[1] + 7, "其中 98 顆沒再分出穩定的群", "s", "start", "mute")

    # children of K1: K2 (8) > K3 (7) > K4 (6); K5 (4) > K7 (3); K6 (4); K8 (3)
    rr = 26
    kids = [(420, 280, 8, GAB, 1, "G A B 群"), (620, 280, 4, EF, 4, "E F 群"),
            (820, 280, 4, EF, 0, "E F 群"), (1020, 280, 3, H, 1, "H 群")]
    for x, y, n, col, spec, grp in kids:
        s.arrow(k1[0], k1[1] + r, x, y - rr - 4, c="line2", sw=3, head=10)
        group(x, y, n, col, rr)
        s.text(x + 36, y - 4, f"{n} 顆", "b", "start")
        s.text(x + 36, y + 22, f"+{spec} 個位置", "s", "start", "ink2")
        s.text(x + 36, y + 48, f"全是 {grp}", "s", "start", col)
    chain = [((420, 280), (420, 390), 7, 0, GAB), ((420, 390), (420, 500), 6, 1, GAB),
             ((620, 280), (620, 390), 3, 2, EF)]
    for (x1, y1), (x2, y2), n, spec, col in chain:
        s.arrow(x1, y1 + rr, x2, y2 - rr - 4, c=col, sw=3, head=10)
        group(x2, y2, n, col, rr)
        s.text(x2 + 36, y2 - 4, f"{n} 顆", "b", "start")
        s.text(x2 + 36, y2 + 22, f"+{spec} 個位置", "s", "start", "ink2")

    # legend (bottom left, like the 11-18 page)
    lx, ly = 0, 420
    s.text(lx, ly, "每個圓＝一群細胞（重抽 200 次，≥ 90% 出現）", "s", "start", "ink2")
    s.circle(lx + 12, ly + 26, 11, None, "cellline", 2, dash=True)
    s.text(lx + 30, ly + 32, "沒有自己的穩定分枝", "s", "start", "ink2")
    s.text(lx, ly + 66, "+N 個位置＝幾乎只在這群細胞出現", "s", "start", "ink2")
    s.text(lx, ly + 100, "顏色＝事後對照上週的細胞分群", "s", "start", "mute")
    s.text(lx, ly + 124, "（不是建樹的輸入）", "s", "start", "mute")
    return s


def main():
    out = Path(sys.argv[1]).resolve()
    s = draw()
    svg = svg_markup(s, "HG008 單細胞獨立建樹（第一輪）")
    html = f"""<html><head><meta charset="utf-8"><link rel="stylesheet" href="{FONTS}">
<style>body{{margin:0}} p,h2{{margin:0}}</style></head><body>
<section style="position:relative; width:1920px; height:1080px; box-sizing:border-box; background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; gap:18px; padding:88px 128px 150px">
<p style="font-size:24px; font-weight:700; letter-spacing:2px; color:#2C5F9E">結果：HG008 單細胞獨立建樹（第一輪）</p>
<h2 style="font-family:'Noto Serif TC', Georgia, serif; font-size:50px; font-weight:700; line-height:1.18">只用單細胞建樹：分出 117 顆一大群和幾個 3–8 顆小群，沒有上週的三層</h2>
{svg}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">2026-11-22 lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree</p>
<p style="font-size:24px; color:#5A6A62">Jaccard + UPGMA，124,762 個位置</p>
</div></section></body></html>"""
    shot = Path.home() / "snap/firefox/common/shot"
    shot.mkdir(parents=True, exist_ok=True)
    page = shot / "sc_independent_tree.html"
    page.write_text(html, encoding="utf-8")
    prof = shot / "prof_sc_tree"
    prof.mkdir(exist_ok=True)
    png = shot / "sc_independent_tree.png"
    subprocess.run(["timeout", "90", "firefox", "--headless", "--no-remote", "--profile", str(prof),
                    "--window-size=1920,1080", "--screenshot", str(png), f"file://{page}"], capture_output=True)
    shutil.copy(png, out)
    shutil.copy(page, out.with_suffix(".html"))
    print(out)


if __name__ == "__main__":
    main()
