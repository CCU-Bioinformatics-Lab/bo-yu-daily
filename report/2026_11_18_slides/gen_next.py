"""2026-11-17 slide 12 next-steps, second version (sketch approved by the user 11-17, BRIEF.md "第 12 頁改版").
Only one direction: add read co-occurrence, and why it helps. No experiment results on the page (user 11-17).
Logic of the pattern table: a read from one cell carries an SNV iff that cell's clone is at or below the SNV's node.
Previous version: live_backup/2026-11-17/before_cooccur_page/. Run once; edit the HTML after."""
from pathlib import Path

OUT = Path(__file__).parent / "project/slides/next-steps.html"
FF = 'font-family="Noto Sans TC, Arial, sans-serif"'
INK, MUT, SUB, GRN, RED, BG, LINE = "#1F2A37", "#46574F", "#5A6A62", "#2F8F6A", "#D23A2E", "#EEF2EF", "#8A9A91"
PUR, TEAL, BLUE, HP1 = "#8456C4", "#2EA57F", "#2C5F9E", "#2C5F9E"


def T(x, y, s, size=18, w=400, fill=INK, a="start"):
    return f'<text x="{x}" y="{y}" text-anchor="{a}" {FF} font-size="{size}" font-weight="{w}" fill="{fill}">{s}</text>'


def line(x1, y1, x2, y2, col=LINE, w=3, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" style="stroke:{col};stroke-width:{w};stroke-linecap:round"{d}/>'


def circ(x, y, r, fill, stroke="#FFFFFF", sw=2):
    return f'<circle cx="{x}" cy="{y}" r="{r}" style="fill:{fill};stroke:{stroke};stroke-width:{sw}"/>'


def star(x, y, r=10, col=RED):
    import math
    pts = []
    for i in range(10):
        rr = r if i % 2 == 0 else r * 0.45
        a = -math.pi / 2 + i * math.pi / 5
        pts.append(f"{x + rr * math.cos(a):.1f},{y + rr * math.sin(a):.1f}")
    return f'<polygon points="{" ".join(pts)}" style="fill:{col};stroke:none"/>'


def arrow(x1, y, x2, col=MUT, w=3):
    return line(x1, y, x2 - 9, y, col, w) + f'<polygon points="{x2},{y} {x2-10},{y-7} {x2-10},{y+7}" style="fill:{col};stroke:none"/>'


def read(x1, x2, y, ax, bx, a, b, r=8):
    """A read: thin line; at each SNV site a solid red dot (carries the SNV) or a hollow circle (does not)."""
    g = line(x1, y, x2, y, INK, 2.5)
    for sx, on in ((ax, a), (bx, b)):
        g += circ(sx, y, r, RED if on else "#FFFFFF", RED if not on else "#FFFFFF", 2.5)
    return g


def node(x, y, label, fill):
    return circ(x, y, 15, fill) + T(x, y + 6, label, 15, 700, "#FFFFFF", "middle")


W, H = 1200, 540
svg = ""

# ---- left: the current problem
svg += f'<rect x="0" y="0" width="350" height="470" rx="12" style="fill:{BG};stroke:none"/>'
svg += T(20, 40, "現在的問題", 22, 700)
svg += T(20, 72, "只看每個 SNV 各自的 read 數", 18, 400, MUT)
svg += line(105, 170, 245, 170, RED, 3, "7 5") + circ(105, 170, 18, PUR) + circ(245, 170, 18, TEAL)
svg += T(105, 132, "CCF 0.47", 19, 700, PUR, "middle") + T(245, 132, "CCF 0.38", 19, 700, TEAL, "middle")
svg += T(175, 218, "只差 0.09", 19, 700, RED, "middle")
svg += T(20, 290, "兩群的 SNV，VAF 範圍重疊", 19, 400)
svg += T(20, 324, "→ 分不出是一群還是兩群", 19, 700)
svg += T(20, 384, "也分不出兩群是", 19, 400)
svg += T(20, 418, "上下（一條線）還是兄弟", 19, 700)
svg += arrow(360, 128, 398)

# ---- right top: one chromosome, two SNVs, one read across both
X0 = 410
svg += T(X0, 34, "加入 read 共現：一條 read 同時看兩個 SNV", 22, 700, BLUE)
AX, BX = 700, 900
svg += star(AX, 70, 12) + star(BX, 70, 12)
svg += T(AX, 54, "SNV A", 17, 700, RED, "middle") + T(BX, 54, "SNV B", 17, 700, RED, "middle")
svg += f'<rect x="600" y="84" width="400" height="16" rx="8" style="fill:{HP1};stroke:none"/>'
svg += T(588, 98, "HP1", 18, 700, HP1, "end")
svg += read(650, 950, 128, AX, BX, True, True)
svg += T(962, 134, "一條 read 跨過 A 和 B", 17, 400, MUT)
svg += circ(660, 160, 7, RED, "#FFFFFF", 2) + T(674, 166, "帶這個 SNV", 16, 400, MUT)
svg += circ(800, 160, 7, "#FFFFFF", RED, 2.5) + T(814, 166, "沒帶", 16, 400, MUT)

# ---- right middle: three trees
LBL, COLS = 410, (640, 840, 1040)        # row-label column, then 3 column centres (width 200 each)
for cx in COLS:
    svg += f'<rect x="{cx-95}" y="182" width="190" height="288" rx="12" style="fill:{BG};stroke:none"/>'
for cx, name in zip(COLS, ("同一群", "上下：A 在 B 上", "兄弟")):
    svg += T(cx, 212, name, 20, 700, INK, "middle")
ty = 238
cx = COLS[0]   # same clone: trunk -> one node with A and B
svg += line(cx, ty, cx, ty + 56, LINE, 3) + node(cx, ty, "", LINE) + node(cx, ty + 56, "AB", PUR)
cx = COLS[1]   # chain: trunk -> A -> B
svg += line(cx, ty, cx, ty + 84, LINE, 3) + node(cx, ty, "", LINE) + node(cx, ty + 42, "A", PUR) + node(cx, ty + 84, "B", TEAL)
cx = COLS[2]   # siblings: trunk -> A, trunk -> B
svg += line(cx, ty, cx - 34, ty + 56, LINE, 3) + line(cx, ty, cx + 34, ty + 56, LINE, 3)
svg += node(cx, ty, "", LINE) + node(cx - 34, ty + 56, "A", PUR) + node(cx + 34, ty + 56, "B", TEAL)
svg += T(LBL, ty + 6, "灰圓＝主幹", 16, 400, MUT)
svg += T(LBL, ty + 32, "彩圓＝一群細胞", 16, 400, MUT)
svg += T(LBL, ty + 58, "字＝這群帶的 SNV", 16, 400, MUT)

# ---- right bottom: which reads can appear
rows = (("兩個都帶", True, True, ("✓", "✓", "✗")),
        ("只帶 A", True, False, ("✗", "✓", "✓")),
        ("只帶 B", False, True, ("✗", "✗", "✓")))
svg += T(LBL, 362, "會看到這種 read 嗎？", 17, 700, INK)
for i, (name, a, b, marks) in enumerate(rows):
    y = 394 + i * 30
    svg += read(LBL + 6, LBL + 70, y, LBL + 16, LBL + 60, a, b, 7) + T(LBL + 84, y + 6, name, 18, 700)
    for cx, m in zip(COLS, marks):
        ok = m == "✓"
        svg += T(cx, y + 7, f"{m} {'會' if ok else '不會'}", 19, 700, GRN if ok else RED, "middle")

# ---- bottom lines
svg += T(0, 506, "重點：三種情況「不會出現」的 read 都不同 → 看有沒有這種 read 就分得出；不是比 VAF 大小，所以 CCF 很近也有機會", 20, 700, INK)
svg += T(0, 534, "條件：兩個 SNV 在同一條 HP，距離小於 read 長度（long read 約數十 kb），而且要有夠多 read 跨過兩個 SNV", 18, 400, SUB)

TITLE = "加入 read 共現：CCF 相近時，也有機會分出群和樹形"
NOTES = ("這頁講下一步的改進方向：加入 read 共現。左邊是現在的問題：重建只看每個 SNV 各自的 read 數。"
         "兩群的 CCF 如果只差 0.09，兩群 SNV 的 VAF 範圍重疊，分不出是一群還是兩群，也分不出兩群是上下還是兄弟。"
         "右邊是 read 共現：long read 夠長，一條 read 可以同時跨過同一條 HP 上的兩個 SNV。這條 read 來自一顆細胞，"
         "所以它帶哪幾個 SNV，就反映這顆細胞屬於哪一群。三種情況會看到不同的 read："
         "同一群時，不會有只帶一個 SNV 的 read；上下時，A 在上、B 在下，帶 B 的細胞一定帶 A，所以不會有只帶 B 的 read；"
         "兄弟時，沒有細胞同時帶 A 和 B，所以不會有兩個都帶的 read。"
         "這裡看的是有沒有某種 read，不是比 VAF 大小，所以 CCF 很近也有機會分出來。"
         "條件是兩個 SNV 在同一條 HP、距離小於 read 長度，而且要有夠多 read 跨過兩個 SNV。")
html = f'''<section id="next-steps" style="display:flex; flex-direction:column; gap:18px; padding:88px 128px 150px; background:#fbfbf8">
  <p style="font-family:'Noto Sans TC', Arial, sans-serif; font-size:24px; font-weight:700; letter-spacing:2px; color:#2c5f9e">下一步：改進方向</p>
  <h2 style="font-family:'Noto Serif TC', Georgia, serif; font-size:50px; font-weight:700; line-height:1.18; color:#1f2a37">{TITLE}</h2>
  <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" aria-label="{TITLE}" style="width:1664px; height:{1664 * H / W:.0f}px">{svg}</svg>
  <div style="position:absolute; right:128px; bottom:64px; left:128px; display:flex; flex-direction:row; justify-content:space-between">
    <p style="font-family:'Noto Sans TC', Arial, sans-serif; font-size:24px; color:#5a6a62">2026-11-18 HP 加進樹重建：模擬與 HG008</p>
    <p style="font-family:'Noto Sans TC', Arial, sans-serif; font-size:24px; color:#5a6a62">12 / 12</p>
  </div>
  <aside>{NOTES}</aside>
</section>
'''
OUT.write_text(html, encoding="utf-8")
print(OUT)
