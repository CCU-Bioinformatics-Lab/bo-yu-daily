"""2026-11-17 redraw (user-approved sketches): ref-steps steps 4-6, ref-sc-steps steps 2-4, sim-why cell 1 text.
Edits the slide HTML in place; run once. Pages are HTML-direct after this (report_rule P-6)."""
import re
from pathlib import Path
S = Path(__file__).parent / "project/slides"
FF = 'font-family="Noto Sans TC, Arial, sans-serif"'
INK, MUT, GRN, RED, PUR, GLD, TEAL, GREY = "#1F2A37", "#5A6A62", "#2F8F6A", "#D23A2E", "#8456C4", "#D8A31E", "#2EA57F", "#BCC7C0"

def T(x, y, s, size=18, w=400, fill=INK, a="start"):
    return f'<text x="{x}" y="{y}" text-anchor="{a}" {FF} font-size="{size}" font-weight="{w}" fill="{fill}">{s}</text>'
def check(x, y): return f'<path d="M{x} {y} L{x+5.6} {y+5.6} L{x+16} {y-6.4}" style="fill:none;stroke:{GRN};stroke-width:4;stroke-linejoin:round;stroke-linecap:round"/>'
def cross(x, y): return (f'<line x1="{x}" y1="{y-7}" x2="{x+14}" y2="{y+7}" style="stroke:{RED};stroke-width:4;stroke-linecap:round"/>'
                         f'<line x1="{x}" y1="{y+7}" x2="{x+14}" y2="{y-7}" style="stroke:{RED};stroke-width:4;stroke-linecap:round"/>')
def star(cx, cy, r=9, fill=RED):
    import math
    pts = " ".join(f"{cx+(r if i%2==0 else r*0.42)*math.sin(i*math.pi/5):.1f},{cy-(r if i%2==0 else r*0.42)*math.cos(i*math.pi/5):.1f}" for i in range(10))
    return f'<polygon points="{pts}" style="fill:{fill};stroke:none"/>'
def swap_group(s, transform, new):
    i = s.index(f'<g transform="{transform}">'); j = s.index("</g>", i) + 4
    return s[:i] + new + s[j:]
def rep(s, a, b, n=1):
    assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)

# ---------- page 3: ref-steps ----------
p = S / "ref-steps.html"; s = p.read_text()
# step 4: three classes of SNV by how many of the 8 clones carry it
g = ""
rows = [(344, "8 株都有", 8, "7,784 個 SNV", "→ 共同祖先的突變", INK), (388, "2–7 株有", 4, "1,203 個 SNV", "→ 用來排分支", INK), (432, "只有 1 株有", 1, "3,593 個 SNV", "→ 不用", MUT)]
for y, lab, n, cnt, use, col in rows:
    g += T(16, y, lab, 18, 700, col)
    for k in range(8):
        g += f'<rect x="{122+k*17}" y="{y-13}" width="14" height="14" rx="2" style="fill:{RED if k < n else "#FFFFFF"};stroke:#6F7F76;stroke-width:1.2"/>'
    g += T(266, y, cnt, 18, 700, col) + T(122, y + 21, use, 18, 400, GRN if col == INK else MUT)
g += T(16, 484, "每格＝一株選殖株；紅色＝帶這個 SNV", 18, 400, MUT)
s = swap_group(s, "translate(110.5 286.5) scale(1.05)", g)
# step 5: why "no SNV seen" can be false
g = ""
for y, lab in ((350, "株 A"), (400, "株 B"), (450, "株 C")):
    g += T(421, y + 5, lab, 20, 700)
bar = lambda x, y, w: f'<rect x="{x}" y="{y-7}" width="{w}" height="14" rx="7" style="fill:{GREY};stroke:none"/>'
g += bar(476, 350, 150) + star(551, 350) + T(476, 374, "看到 SNV", 18, 400, MUT) + check(650, 352) + T(674, 356, "算「有」", 18, 700, GRN)
g += bar(476, 400, 45) + bar(581, 400, 45) + f'<rect x="525" y="393" width="52" height="14" rx="4" style="fill:none;stroke:{RED};stroke-width:2" stroke-dasharray="4 3"/>'
g += T(476, 424, "這段染色體丟了", 18, 400, MUT) + cross(651, 400) + T(674, 406, "不用", 18, 700, RED)
g += bar(476, 450, 150) + T(476, 474, "染色體在，沒有 SNV", 18, 400, MUT) + check(650, 452) + T(674, 456, "真的「沒有」", 18, 700, GRN)
s = swap_group(s, "translate(479.5 288.0) scale(1.0)", g)
# step 6: nested sets make a tree; partly overlapping sets do not
box = lambda x, y, w, h, c: f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="14" style="fill:none;stroke:{c};stroke-width:3"/>'
g = check(830, 340) + T(854, 344, "排得成樹", 18, 700, GRN)
g += box(828, 360, 160, 96, PUR) + T(846, 414, "E　F", 20, 700) + box(904, 380, 72, 56, GLD) + T(940, 415, "C D", 20, 700, a="middle")
g += T(908, 480, "一群完全在另一群裡", 18, 400, MUT, "middle")
g += f'<line x1="1004" y1="330" x2="1004" y2="488" style="stroke:#8A9A91;stroke-width:1.5;stroke-linecap:round" stroke-dasharray="5 4"/>'
g += cross(1022, 338) + T(1046, 344, "排不成樹", 18, 700, RED)
g += box(1018, 360, 104, 96, "#46574F") + box(1086, 360, 100, 96, RED).replace('stroke-width:3"', 'stroke-width:3" stroke-dasharray="6 4"')
g += T(1052, 414, "A B", 20, 700, a="middle") + T(1104, 414, "E", 20, 700, a="middle") + T(1154, 414, "F", 20, 700, a="middle")
g += T(1102, 480, "兩群只重疊一部分", 18, 400, MUT, "middle")
s = swap_group(s, "translate(884.5 288.0) scale(1.0)", g)
s = rep(s, "目的：分支只能包住或分開，不能交叉", "方框＝帶同一批 SNV 的株（示意）")
p.write_text(s)

# ---------- page 5: ref-sc-steps ----------
p = S / "ref-sc-steps.html"; s = p.read_text()
s = rep(s, ">＋127 個</text><", ">＋SNV</text><", 1) if s.count(">＋127 個</text><") == 1 else s
s = rep(s, ">判斷帶不帶<", ">判斷一顆細胞帶不帶分支的 SNV<")
g = f'<rect x="478" y="339" width="96" height="30" rx="15" style="fill:none;stroke:{GRN};stroke-width:2"/>' + T(526, 360, "實際例子", 18, 400, GRN, "middle")
g += T(24, 392, "共同祖先的 SNV", 20, 700) + T(236, 392, "抓到 89%", 20, 700)
g += T(24, 418, "每顆細胞都該有 → 89%＝這顆細胞的偵測率", 18, 400, "#46574F")
g += f'<line x1="24" y1="434" x2="398" y2="434" style="stroke:#D4DCD6;stroke-width:1.5"/>'
g += T(24, 466, "+127 個 SNV 的分支", 20, 700, TEAL) + T(236, 466, "抓到 91%", 20, 700) + T(334, 466, "→ 有", 20, 700, GRN)
g += T(24, 490, "和 89% 差不多", 18, 400, "#46574F")
g += T(24, 530, "+14 個 SNV 的分支", 20, 700, PUR) + T(236, 530, "抓到 0%", 20, 700) + T(334, 530, "→ 沒有", 20, 700, RED)
s = swap_group(s, "translate(8.0 299.0) scale(1.3)", g)
s = rep(s, '<line x1="382.0" y1="358.0" x2="382.0" y2="536.0"', '<line x1="416.0" y1="380.0" x2="416.0" y2="536.0"')
for y, old, new in ((408, "目的", "目的"), (440, "先量這顆細胞", "先量這顆細胞的"), (470, "的抓取率；", "偵測率；分支"), (500, "分支和它差不多＝有", "和它差不多＝有")):
    s = rep(s, f'<text x="396.0" y="{y}.0" text-anchor="start" {FF} font-size="18" font-weight="400" fill="{GRN if y == 408 else INK}">{old}</text>',
            T(430, y + 12, new, 18, 400, GRN if y == 408 else INK))
s = rep(s, ">檢查一層套一層<", ">檢查是否一層套一層（nested）<")
ell = lambda cx, cy, rx, ry, c: f'<ellipse cx="{cx}" cy="{cy}" rx="{rx}" ry="{ry}" style="fill:none;stroke:{c};stroke-width:3"/>'
g = ell(798, 448, 170, 94, TEAL) + ell(826, 462, 124, 66, PUR) + ell(850, 478, 70, 38, GLD)
g += T(798, 382, "帶 +127 的細胞 111 顆", 18, 700, TEAL, "middle") + T(826, 424, "也帶 +14 的 48 顆", 18, 700, PUR, "middle")
g += T(850, 474, "也帶 +68 的", 18, 700, "#9A7412", "middle") + T(850, 498, "16 顆", 18, 700, "#9A7412", "middle")
s = swap_group(s, "translate(616.0 299.0) scale(1.3)", g)
s = rep(s, ">內層必在外層裡<", ">帶內層的細胞<")
s = rep(s, f'{T("1004.0", "470.0", "違反 0 顆")}', T("1004.0", "470.0", "一定也帶外層") + T("1004.0", "500.0", "違反：0 顆", 18, 700) + T("1004.0", "530.0", "（共 119 顆）", 18, 400, MUT))
s = s.replace("抓取率", "偵測率")
p.write_text(s)

# ---------- page 10: sim-why, drop the three "given true CCF" lines (user 11-17) ----------
p = S / "sim-why.html"; s = p.read_text()
for frag in ("就算直接給每個 SNV 的真實 CCF，", "CCF 差 &lt; 0.1 的群也只找回", "60×：0–10%　400×：20–57%"):
    m = re.search(r"<text[^>]*>" + re.escape(frag) + r"</text>", s); assert m, frag; s = s.replace(m.group(), "")
s = rep(s, "就算直接給每個 SNV 的真實 CCF，CCF 差不到 0.1 的群，60× 也只找回一成以下。", "")
p.write_text(s)
