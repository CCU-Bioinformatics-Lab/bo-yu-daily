"""2026-11-17 new slide next-steps (sketch approved by the user 11-17, BRIEF.md "每頁草圖：新增第 12 頁").
Numbers: lab_report/haploclone_reconstruction/2026-11-17_c08_search_vs_score (3/2/3/2 trees, +167/-346 tree 3, -27/+35 tree 7, 0.7),
2026-11-16_cooccurrence_oracle §4.2 and §8 (1-2 pairs, ~80 pairs, ~2%), 2026-11-15_hg008_snv_pairs (5,816),
2026-11-15_close_ccf_oracle §6 (5 clones: right count 0/10). Run once; edit the HTML after."""
from pathlib import Path

OUT = Path(__file__).parent / "project/slides/next-steps.html"
FF = 'font-family="Noto Sans TC, Arial, sans-serif"'
INK, MUT, SUB, GRN, RED, BG, LINE = "#1F2A37", "#46574F", "#5A6A62", "#2F8F6A", "#D23A2E", "#EEF2EF", "#8A9A91"
PUR, TEAL, YEL, BLUE = "#8456C4", "#2EA57F", "#D8A31E", "#2C5F9E"


def T(x, y, s, size=18, w=400, fill=INK, a="start"):
    return f'<text x="{x}" y="{y}" text-anchor="{a}" {FF} font-size="{size}" font-weight="{w}" fill="{fill}">{s}</text>'


def line(x1, y1, x2, y2, col=LINE, w=3, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" style="stroke:{col};stroke-width:{w};stroke-linecap:round"{d}/>'


def circ(x, y, r, fill, stroke="#FFFFFF", sw=2):
    return f'<circle cx="{x}" cy="{y}" r="{r}" style="fill:{fill};stroke:{stroke};stroke-width:{sw}"/>'


def half(x, y, r, c1, c2):
    return (f'<path d="M{x} {y-r} A{r} {r} 0 0 0 {x} {y+r} Z" style="fill:{c1};stroke:none"/>'
            f'<path d="M{x} {y-r} A{r} {r} 0 0 1 {x} {y+r} Z" style="fill:{c2};stroke:none"/>'
            f'<circle cx="{x}" cy="{y}" r="{r}" style="fill:none;stroke:#FFFFFF;stroke-width:2"/>')


def star(x, y, r=8, col=RED):
    import math
    pts = []
    for i in range(10):
        rr = r if i % 2 == 0 else r * 0.45
        a = -math.pi / 2 + i * math.pi / 5
        pts.append(f"{x + rr * math.cos(a):.1f},{y + rr * math.sin(a):.1f}")
    return f'<polygon points="{" ".join(pts)}" style="fill:{col};stroke:none"/>'


def arrow(x1, y, x2, col=MUT, w=3):
    return line(x1, y, x2 - 9, y, col, w) + f'<polygon points="{x2},{y} {x2-10},{y-6} {x2-10},{y+6}" style="fill:{col};stroke:none"/>'


def read_bar(x, y, wid, sites):
    """A read: grey bar; sites = [(dx, 'alt'|'ref')]: solid red dot = alt, hollow white dot = ref."""
    g = f'<rect x="{x}" y="{y-6}" width="{wid}" height="12" rx="6" style="fill:#BCC7C0;stroke:none"/>'
    for dx, kind in sites:
        g += circ(x + dx, y, 8, RED if kind == "alt" else "#FFFFFF", RED if kind == "ref" else "#FFFFFF", 2.5)
    return g


def badge(x, y, s, col):
    w = 18 * len(s) * 0.62 + 28
    return (f'<rect x="{x}" y="{y-21}" width="{w:.0f}" height="30" rx="15" style="fill:none;stroke:{col};stroke-width:2"/>'
            + T(x + w / 2, y, s, 17, 400, col, "middle"))


W, ROW0, RH, GAP = 1200, 88, 96, 8
C1, C2, C3 = (0, 470), (512, 846), (870, 1200)
svg = ""
# goal band
svg += T(0, 24, "目標", 20, 700, BLUE)
svg += T(60, 24, "① 群數對", 20, 700, INK) + arrow(160, 17, 214) + T(226, 24, "② 樹拓樸對", 20, 700, INK)
svg += T(360, 24, "（不要求每個 SNV 都分到對的群）", 18, 400, SUB)
# column headers
svg += T(C1[0] + 8, 68, "失敗原因（3 群、60×、加 HP）", 19, 700, INK) + badge(C1[1] - 104, 68, "實際結果", GRN)
svg += T(C2[0] + 8, 68, "改進方向", 19, 700, INK) + badge(C2[0] + 100, 68, "還沒做", LINE)
svg += circ(C2[0] + 214, 61, 7, RED, "#FFFFFF", 2) + T(C2[0] + 226, 67, "alt", 17, 400, MUT)
svg += circ(C2[0] + 272, 61, 7, "#FFFFFF", RED, 2.5) + T(C2[0] + 284, 67, "ref", 17, 400, MUT)
svg += T(C3[0] + 8, 68, "目前困難", 19, 700, INK)


def ry(i):
    return ROW0 + i * (RH + GAP)


for i in range(4):
    y0 = ry(i)
    for (a, b) in (C1, C2, C3):
        svg += f'<rect x="{a}" y="{y0}" width="{b-a}" height="{RH}" rx="10" style="fill:{BG};stroke:none"/>'
    svg += arrow(C1[1] + 6, y0 + RH / 2, C2[0] - 6)

# row 1: data cannot separate
y = ry(0)
svg += T(14, y + 30, "① 資料分不開", 20, 700) + T(14, y + 58, "10 棵中 3 棵", 18, 400, MUT)
svg += line(300, y + 50, 390, y + 50, RED, 2.5, "6 4") + circ(300, y + 50, 11, PUR) + circ(390, y + 50, 11, TEAL)
svg += T(300, y + 28, "CCF 0.47", 17, 700, PUR, "middle") + T(390, y + 28, "CCF 0.38", 17, 700, TEAL, "middle")
svg += T(345, y + 84, "只差 0.09，VAF 重疊", 17, 400, MUT, "middle")
x = C2[0]
svg += T(x + 14, y + 30, "加 read 共現", 20, 700)
svg += read_bar(x + 176, y + 24, 140, [(35, "alt"), (105, "alt")])
svg += T(x + 246, y + 52, "一條 read 跨兩個 SNV", 16, 400, MUT, "middle")
svg += T(x + 14, y + 84, "1–2 對 SNV 就看得出是兩群", 18, 400, INK)
x = C3[0]
svg += T(x + 14, y + 30, "模擬：相近兩群之間只有 0–7 對", 18, 400)
svg += T(x + 14, y + 57, "SNV：模擬 1,000 個、HG008 5,816 個", 18, 400)
svg += T(x + 14, y + 84, "→ 模擬要放更多 SNV", 18, 700, BLUE)

# row 2: score prefers merging
y = ry(1)
svg += T(14, y + 30, "② 評分偏好併群", 20, 700) + T(14, y + 58, "10 棵中 2 棵", 18, 400, MUT)
svg += T(14, y + 84, "例：0.54、0.36 被併掉", 17, 400, MUT)
base, sc = y + 50, 0.1
svg += line(240, base, 290, base, MUT, 1.5)
svg += f'<rect x="250" y="{base-167*sc:.1f}" width="30" height="{167*sc:.1f}" style="fill:{GRN};stroke:none"/>'
svg += f'<rect x="250" y="{base}" width="30" height="{346*sc:.1f}" style="fill:{MUT};stroke:none"/>'
svg += T(292, base - 6, "+167 資料支持分開", 17, 700, GRN)
svg += T(292, base + 30, "−346 多一群的扣分", 17, 700, MUT)
x = C2[0]
svg += T(x + 14, y + 30, "先 SNV 分群，再形成樹拓樸", 20, 700)
for k in range(5):
    svg += star(x + 30 + k * 18, y + 62, 8)
svg += arrow(x + 124, y + 62, x + 164)
for k, c in enumerate((LINE, PUR, TEAL)):
    svg += circ(x + 184 + k * 30, y + 62, 11, c)
svg += arrow(x + 254, y + 62, x + 290)
svg += line(x + 312, y + 46, x + 300, y + 80, LINE, 2.5) + line(x + 312, y + 46, x + 324, y + 80, LINE, 2.5)
svg += circ(x + 312, y + 46, 6, LINE, "#FFFFFF", 1.5) + circ(x + 300, y + 80, 6, PUR, "#FFFFFF", 1.5) + circ(x + 324, y + 80, 6, TEAL, "#FFFFFF", 1.5)
svg += T(x + 66, y + 90, "SNV", 16, 400, MUT, "middle") + T(x + 214, y + 90, "3 群", 16, 400, MUT, "middle")
x = C3[0]
svg += T(x + 14, y + 30, "只看 read 計數，群數常選錯", 18, 400)
svg += T(x + 14, y + 57, "（之前 5 群的模擬：10 棵樹全錯）", 18, 400)
svg += T(x + 14, y + 84, "→ 分群也要用 read 共現", 18, 700, BLUE)

# row 3: search cannot reach
y = ry(2)
svg += T(14, y + 30, "③ 搜尋走不到", 20, 700) + T(14, y + 58, "10 棵中 3 棵", 18, 400, MUT)
svg += T(14, y + 84, "橫軸：搬幾個 SNV；縱軸：分數", 16, 400, MUT)
pts = [(0, 0), (1, -7.2), (2, -10.5), (5, -17.4), (10, -23.8), (20, -26.8), (40, -20.2), (80, 9.1), (120, 11.6),
       (160, 22.2), (200, 28.0), (240, 34.5), (256, 35.1), (280, 33.4), (320, 21.5), (400, 1.3), (499, -3.7)]
ox, oy, sx, sy = 256, y + 52, 90 / 500, 1.0
path = " ".join(f"{'M' if k == 0 else 'L'}{ox + a * sx:.1f} {oy - b * sy:.1f}" for k, (a, b) in enumerate(pts))
svg += line(ox, oy, ox + 90, oy, LINE, 1.2, "3 3")
svg += f'<path d="{path}" style="fill:none;stroke:{INK};stroke-width:2.5;stroke-linejoin:round"/>'
svg += circ(ox, oy, 5, RED, RED, 1) + circ(ox + 256 * sx, oy - 35.1 * sy, 5, GRN, GRN, 1)
svg += T(360, y + 28, "3 群的樹 +35", 17, 700, GRN) + T(360, y + 56, "起點：2 群", 17, 700, RED) + T(360, y + 84, "要先降 27 分", 17, 700, RED)
x = C2[0]
svg += T(x + 14, y + 30, "一次搬一整群 SNV", 20, 700)
svg += half(x + 40, y + 58, 13, PUR, TEAL) + arrow(x + 62, y + 58, x + 104)
svg += circ(x + 122, y + 58, 12, PUR) + circ(x + 152, y + 58, 12, TEAL)
svg += T(x + 180, y + 64, "一步切成兩群", 17, 400, MUT)
svg += T(x + 14, y + 88, "（也能一步併回）", 16, 400, MUT)
x = C3[0]
svg += T(x + 14, y + 30, "要改取樣程式", 18, 400)
svg += T(x + 14, y + 57, "只救這一類；② 那種還是會併群", 18, 400)

# row 4: topology cannot be told apart
y = ry(3)
svg += T(14, y + 30, "④ 樹形分不出", 20, 700) + T(14, y + 58, "10 棵中 2 棵", 18, 400, MUT)


def small_tree(cx, top, chain):
    g = ""
    if chain:
        g += line(cx, top, cx, top + 25, LINE, 2.5) + line(cx, top + 25, cx, top + 50, LINE, 2.5)
        g += circ(cx, top, 8, LINE) + circ(cx, top + 25, 8, PUR) + circ(cx, top + 50, 8, TEAL)
    else:
        g += line(cx, top, cx - 18, top + 40, LINE, 2.5) + line(cx, top, cx + 18, top + 40, LINE, 2.5)
        g += circ(cx, top, 8, LINE) + circ(cx - 18, top + 40, 8, PUR) + circ(cx + 18, top + 40, 8, TEAL)
    return g


svg += small_tree(200, y + 18, False) + T(200, y + 88, "兄弟", 16, 400, MUT, "middle")
svg += T(252, y + 52, "vs", 17, 700, MUT, "middle")
svg += small_tree(300, y + 18, True) + T(330, y + 88, "一條線", 16, 400, MUT, "middle")
svg += T(410, y + 42, "分數", 17, 400, MUT, "middle") + T(410, y + 66, "只差 0.7", 17, 700, INK, "middle")
x = C2[0]
svg += T(x + 14, y + 30, "read 共現看樹形", 20, 700)
svg += read_bar(x + 196, y + 24, 124, [(30, "alt"), (94, "ref")])
svg += T(x + 14, y + 58, "兄弟：一條 read 不會同時", 18, 400, INK) + T(x + 14, y + 84, "帶兩群的 SNV", 18, 400, INK)
x = C3[0]
svg += T(x + 14, y + 30, "要有跨兩群的 SNV 對", 18, 400)
svg += T(x + 14, y + 57, "HG008 的密度：只有約 2% 的 SNV", 18, 400)
svg += T(x + 14, y + 84, "有跨群 SNV 對（模擬估計）", 18, 400)

svg += T(0, ry(3) + RH + 30, "分數＝重建程式給一棵樹的評分（log 尺度，越高越好）；②③④ 各取一棵樹為例", 17, 400, SUB)
H = ry(3) + RH + 40
html = f'''<section id="next-steps" style="display:flex; flex-direction:column; gap:18px; padding:88px 128px 150px; background:#fbfbf8">
  <p style="font-family:'Noto Sans TC', Arial, sans-serif; font-size:24px; font-weight:700; letter-spacing:2px; color:#2c5f9e">下一步：改進方向與困難</p>
  <h2 style="font-family:'Noto Serif TC', Georgia, serif; font-size:50px; font-weight:700; line-height:1.18; color:#1f2a37">先把群數做對、再做樹拓樸；四種失敗各要不同的改法</h2>
  <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" aria-label="先把群數做對、再做樹拓樸；四種失敗各要不同的改法" style="width:1664px; height:{1664 * H / W:.0f}px">{svg}</svg>
  <div style="position:absolute; right:128px; bottom:64px; left:128px; display:flex; flex-direction:row; justify-content:space-between">
    <p style="font-family:'Noto Sans TC', Arial, sans-serif; font-size:24px; color:#5a6a62">2026-11-18 HP 加進樹重建：模擬與 HG008</p>
    <p style="font-family:'Noto Sans TC', Arial, sans-serif; font-size:24px; color:#5a6a62">12 / 12</p>
  </div>
  <aside>這頁要看的是下一步。目標是先把群數做對，再把樹拓樸做對；每個 SNV 都分對不是目標。左邊是 3 群、60× 的 10 棵模擬樹，重建失敗分成四種原因。第一種，兩群 CCF 只差 0.09，資料本身分不開，改法是加 read 共現，一條 read 跨過兩個 SNV，一兩對就看得出是兩群；困難是模擬每棵樹只有約 80 對，要放更多 SNV。第二種，資料支持分開，但多一群的扣分更大，所以被併掉；改法是先把 SNV 分群再排樹，但只看計數群數常選錯，分群也要用共現。第三種，有更好的 3 群樹，但要先降 27 分才走得到；改法是一次搬一整群，但只救這一類。第四種，兄弟和一條線分數只差 0.7；共現可以分，兄弟的 read 不會同時帶兩群的 SNV，但要有跨兩群的 SNV 對。中間這些改法都還沒做，請老師決定先做哪一個。</aside>
</section>
'''
OUT.write_text(html, encoding="utf-8")
print(OUT)
