"""2026-11-17 new slide sim-cases (user-approved sketch): SNV clustering good/bad, topology perfect/wrong, 400x.
Numbers: lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat (c04_depth400 trees 1 and 10; per-run parents read
from /bip8_disk/boyu114/diplosim_ofat_2026-11-14/c04_depth400/work run_s*_map.{tsv,nwk}). Run once; edit HTML after."""
from pathlib import Path
OUT = Path(__file__).parent / "project/slides/sim-cases.html"
FF = 'font-family="Noto Sans TC, Arial, sans-serif"'
INK, MUT, GRN, RED, BG = "#1F2A37", "#46574F", "#2F8F6A", "#D23A2E", "#EEF2EF"
C = {"1.00": "#46574F", "0.78": "#1B7F8C", "0.59": "#2EA57F", "0.34": "#8456C4", "0.08": "#D8A31E",
     "0.71": "#1B7F8C", "0.28": "#C2557A", "0.24": "#8456C4", "0.01": "#D8A31E"}

def T(x, y, s, size=18, w=400, fill=INK, a="start"):
    return f'<text x="{x}" y="{y}" text-anchor="{a}" {FF} font-size="{size}" font-weight="{w}" fill="{fill}">{s}</text>'
def edge(a, b, col="#8A9A91", dash=False):
    d = ' stroke-dasharray="6 4"' if dash else ""
    return f'<line x1="{a[0]}" y1="{a[1]}" x2="{b[0]}" y2="{b[1]}" style="stroke:{col};stroke-width:3;stroke-linecap:round"{d}/>'
def node(p, lab, label=True, side="right", merged=None):
    x, y = p
    if merged:
        c1, c2 = C[merged[0]], C[merged[1]]
        g = (f'<path d="M{x} {y-11} A11 11 0 0 0 {x} {y+11} Z" style="fill:{c1};stroke:none"/>'
             f'<path d="M{x} {y-11} A11 11 0 0 1 {x} {y+11} Z" style="fill:{c2};stroke:none"/>'
             f'<circle cx="{x}" cy="{y}" r="11" style="fill:none;stroke:#FFFFFF;stroke-width:2"/>')
    else:
        g = f'<circle cx="{x}" cy="{y}" r="11" style="fill:{C[lab]};stroke:#FFFFFF;stroke-width:2"/>'
    if label:
        g += T(x + 17, y + 6, lab, 18, 700, INK) if side == "right" else T(x - 17, y + 6, lab, 18, 700, INK, "end")
    return g
def tree(nodes, edges, labels=True, red_edge=None):
    g = ""
    for a, b in edges:
        g += edge(nodes[a][0], nodes[b][0], RED if red_edge == (a, b) else "#8A9A91")
    for k, (p, side) in nodes.items():
        g += node(p, k, labels, side)
    return g
def check(x, y): return f'<path d="M{x} {y} L{x+6} {y+6} L{x+18} {y-7}" style="fill:none;stroke:{GRN};stroke-width:4;stroke-linejoin:round;stroke-linecap:round"/>'
def cross(x, y): return (f'<line x1="{x}" y1="{y-8}" x2="{x+16}" y2="{y+8}" style="stroke:{RED};stroke-width:4;stroke-linecap:round"/>'
                         f'<line x1="{x}" y1="{y+8}" x2="{x+16}" y2="{y-8}" style="stroke:{RED};stroke-width:4;stroke-linecap:round"/>')
def arrow(x, y): return (f'<line x1="{x}" y1="{y}" x2="{x+34}" y2="{y}" style="stroke:{MUT};stroke-width:3;stroke-linecap:round"/>'
                         f'<polygon points="{x+44},{y} {x+34},{y-6} {x+34},{y+6}" style="fill:{MUT};stroke:none"/>')
def card(x, y, title, ok):
    g = f'<rect x="{x}" y="{y}" width="592" height="236" rx="12" style="fill:{BG};stroke:none"/>'
    g += (check(x + 16, y + 26) if ok else cross(x + 16, y + 26)) + T(x + 44, y + 33, title, 21, 700)
    g += f'<rect x="{x+484}" y="{y+12}" width="96" height="30" rx="15" style="fill:none;stroke:{GRN};stroke-width:2"/>' + T(x + 532, y + 33, "實際結果", 18, 400, GRN, "middle")
    return g

svg = ""
# ① clustering good: tree 1, full chain
X, Y = 0, 0
svg += card(X, Y, "SNV 分群分得好：第 1 棵", True)
svg += T(X + 110, Y + 66, "真值", 18, 700, MUT, "middle") + T(X + 410, Y + 66, "重建（4 次都 5／5 群）", 18, 700, MUT, "middle")
def t1(ox, labels):
    n = {"1.00": ((ox, 84), "right"), "0.78": ((ox, 118), "right"), "0.59": ((ox, 152), "right"),
         "0.34": ((ox - 32, 190), "left"), "0.08": ((ox + 32, 190), "right")}
    return tree(n, [("1.00", "0.78"), ("0.78", "0.59"), ("0.59", "0.34"), ("0.59", "0.08")], labels)
svg += t1(X + 110, True) + arrow(X + 240, Y + 132) + t1(X + 410, True)
svg += T(X + 18, Y + 220, "每群和 CCF 最近的另一群差 ≥ 0.19 → 5 群全找回", 18, 400, MUT)

# ② clustering bad: tree 10
X, Y = 608, 0
svg += card(X, Y, "SNV 分群分不好：第 10 棵", False)
svg += T(X + 120, Y + 66, "真值", 18, 700, MUT, "middle") + T(X + 430, Y + 66, "重建（4 次都併掉）", 18, 700, MUT, "middle")
n = {"1.00": ((X + 120, 88), "right"), "0.71": ((X + 80, 128), "left"), "0.28": ((X + 160, 128), "right"),
     "0.24": ((X + 80, 172), "left"), "0.01": ((X + 160, 172), "right")}
svg += tree(n, [("1.00", "0.71"), ("1.00", "0.28"), ("0.71", "0.24"), ("0.28", "0.01")])
svg += (f'<path d="M{X+95} 170 Q{X+128} 150 {X+150} 136" style="fill:none;stroke:{RED};stroke-width:2.5" stroke-dasharray="5 4"/>')
svg += arrow(X + 252, Y + 132)
r = {"1.00": (X + 430, 84), "0.71": (X + 430, 118), "m": (X + 430, 152), "0.01": (X + 430, 186)}
svg += edge(r["1.00"], r["0.71"]) + edge(r["0.71"], r["m"]) + edge(r["m"], r["0.01"])
svg += node(r["1.00"], "1.00") + node(r["0.71"], "0.71") + node(r["m"], "0.24＋0.28", merged=("0.24", "0.28")) + node(r["0.01"], "0.01")
svg += T(X + 18, Y + 220, "0.24 和 0.28 只差 0.04 → 併成一群，只找回 3／5 群", 18, 400, MUT)

# ③ topology perfect: tree 1 subtree
X, Y = 0, 250
svg += card(X, Y, "樹拓樸完美重建：第 1 棵", True)
svg += T(X + 130, Y + 66, "真值", 18, 700, MUT, "middle") + T(X + 420, Y + 66, "重建（4 次裡 2 次）", 18, 700, MUT, "middle")
def sub(ox, oy, chain=False, red=False):
    if chain:
        n = {"0.59": ((ox, oy), "right"), "0.34": ((ox, oy + 40), "right"), "0.08": ((ox, oy + 80), "right")}
        return tree(n, [("0.59", "0.34"), ("0.34", "0.08")], True, ("0.34", "0.08") if red else None)
    n = {"0.59": ((ox, oy), "right"), "0.34": ((ox - 38, oy + 50), "left"), "0.08": ((ox + 38, oy + 50), "right")}
    return tree(n, [("0.59", "0.34"), ("0.59", "0.08")])
svg += sub(X + 130, Y + 100) + T(X + 275, Y + 146, "＝", 30, 700, INK, "middle") + sub(X + 420, Y + 100)
svg += T(X + 18, Y + 220, "每一群都接在正確的上層", 18, 400, MUT)

# ④ topology wrong: tree 1 subtree, 0.08 under 0.34
X, Y = 608, 250
svg += card(X, Y, "樹拓樸重建不好：第 1 棵", False)
svg += T(X + 130, Y + 66, "真值", 18, 700, MUT, "middle") + T(X + 420, Y + 66, "重建（4 次裡 2 次）", 18, 700, MUT, "middle")
svg += sub(X + 130, Y + 100) + T(X + 275, Y + 146, "≠", 30, 700, RED, "middle") + sub(X + 400, Y + 90, chain=True, red=True)
svg += cross(X + 470, Y + 170) + T(X + 494, Y + 177, "接錯", 18, 700, RED)
svg += T(X + 18, Y + 220, "兩種接法都符合 CCF：0.34＋0.08 ≤ 0.59", 18, 400, MUT)

svg += T(0, 520, "分群全對的 3 棵樹（第 1、3、5 棵）共 12 次重建，樹拓樸完全對 4 次　｜　60× 時每次只找回 0–4 群（共 5 群），樹拓樸 0 次對", 18, 400, MUT)

title = "CCF 差 &lt; 0.1 的兩群會被併掉；分群全對時，樹拓樸也可能接錯"
notes = ("這頁要看的是 400× 的結果：CCF 太接近的兩群會被併成一群；就算每一群都分對，樹拓樸也可能接錯。上排比 SNV 分群。"
         "左上是第 1 棵樹，每一群和最近的另一群都差 0.19 以上，重建 4 次都把 5 群全部找回。右上是第 10 棵樹，0.24 和 0.28 兩群只差 0.04，"
         "紅色虛線標的就是這兩群，重建 4 次都把它們併成一群，畫成半邊一色的圓，所以只找回 3 群。下排比樹拓樸，都用第 1 棵樹，只畫 0.59 以下這一段。"
         "左下是對的：0.34 和 0.08 都接在 0.59 底下，4 次裡有 2 次這樣。右下是錯的：另外 2 次把 0.08 接到 0.34 底下。"
         "兩種接法 CCF 都說得通，因為 0.34 加 0.08 沒有超過 0.59，所以只有一個 sample 時分不出哪個對。最下面一行：分群全對的三棵樹共 12 次重建，"
         "樹拓樸只對 4 次；60× 時每次只找回 0 到 4 群，樹拓樸一次都沒對。")
html = f'''<section id="sim-cases" style="background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; gap:18px; padding:88px 128px 150px">
<p style="font-size:24px; font-weight:700; letter-spacing:2px; color:#2C5F9E">模擬驗證：結果（400×）</p>
<h2 style="font-family:'Noto Serif TC', Georgia, serif; font-size:50px; font-weight:700; line-height:1.18; color:#1F2A37">{title}</h2>
<svg width="1200" height="530" style="width:1664px; height:735px" viewBox="0 0 1200 530" role="img" aria-label="{title}" xmlns="http://www.w3.org/2000/svg">{svg}</svg>

<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; flex-direction:row; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">2026-11-18 HP 加進樹重建：模擬與 HG008</p>
<p style="font-size:24px; color:#5A6A62">10 / 11</p>
</div>
<aside>{notes}</aside>
</section>
'''
OUT.write_text(html)
