"""12-16 deck page purity-left, right after purity-sweep (user 2026-12-20: 「purity低分不好的樹都是那些? 也分類說明」, 「畫成一頁示意圖插入在第15頁後面，不用數量，類別示意圖就好」).
Source lab_report/haploclone_reconstruction/2026-12-20_purity/{README.md,why.txt}: 50 fresh trees at purity 0.3. Drawn trees, all wrong at 0.3 and right at 1.0:
31003 (1.00 / 0.93 / 0.55), 31013 (0.65 / 0.26, 31 SNVs), 31010 (0.37 / 0.22), 31056 (siblings 0.53 / 0.15, no 01 read). Curves are schematic.
"""
import math

from slidekit import S, page, write_page

GREEN = "#3FA535"                                      # HP1-1 reads, as on read-pairs
HEX = {"c1": "#2EA57F", "c2": "#8456C4", "c3": "#D8A31E"}
DARK = {"c1": "c1", "c2": "c2", "c3": "c3d"}
W, H, PW, PG = 1200, 540, 282, 24
s = S("purity-left", W, H)
R, GX, T1, T2 = 18, 57, 142, 268


def half(x, y, r, left, right, sw=3):
    """Merged node (ICONS 兩群被併成一群)."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


def row(x, y, cols, r3):
    for i, c in enumerate(cols):
        cx, r = x + i * GX, r3 if c == "c3" else R
        if i + 1 < len(cols):
            s.line(cx + r, y, cx + GX - (r3 if cols[i + 1] == "c3" else R), y, "line2", 3.5)
        half(cx, y, R + 1, *c) if isinstance(c, tuple) else s.circle(cx, y, r, c, "cellline" if c == "normal" else "on", 2)


def branch(x, y, r3):
    row(x, y, ["normal", "c1"], r3)
    for dy, c, r in ((-28, "c2", R), (28, "c3", r3)):
        d = math.hypot(GX, dy); ux, uy = GX / d, dy / d
        s.line(x + GX + ux * R, y + uy * R, x + 2 * GX - ux * r, y + dy - uy * r, "line2", 3.5)
        s.circle(x + 2 * GX, y + dy, r, c, "on", 2)


def bells(x0, y, curves):
    """Axis plus schematic bells (centre offset, height, half width, colour)."""
    for dx, h, w, c in curves:
        x = x0 + dx
        pts = " ".join(f"{x + t * w / 10:.1f},{y - h * math.exp(-(t / 4) ** 2):.1f}" for t in range(-10, 11))
        s.raw(f'<polygon points="{x - w:.1f},{y} {pts} {x + w:.1f},{y}" style="fill:{HEX[c]};opacity:.55" stroke="{HEX[c]}" stroke-width="2.5"/>')
    s.line(x0 - 92, y, x0 + 92, y, "ink2", 2.5)
    s.text(x0 + 97, y + 7, "VAF", "s", "start", "ink2")


N = "normal"
PANELS = [("CCF 太接近", [N, "c1", "c2", "c3"], [N, ("c1", "c2"), "c3"], R, {1: "1.00", 2: "0.93"}, "CCF 幾乎一樣"),
          ("小 clone", [N, "c1", "c2", "c3"], [N, "c1", ("c2", "c3")], 10, {2: "0.65", 3: "0.26"}, "被大的群蓋過去"),
          ("CCF 差中等", [N, "c1", "c2", "c3"], [N, "c1", ("c2", "c3")], R, {2: "0.37", 3: "0.22"}, "purity 低就疊在一起"),
          ("兄弟變父子", None, [N, "c1", "c2", "c3"], 12, None, "沒有這種 read")]
for i, (title, true, got, r3, ccf, why) in enumerate(PANELS):
    x0 = i * (PW + PG); cx = x0 + PW / 2; tx = x0 + 84
    s.rect(x0, 0, PW, H, "panel", r=14)
    s.text(cx, 48, title, "big", "middle", "ink")
    s.text(x0 + 12, T1 + 7, "真值", "b", "start", "ink2"); s.text(x0 + 12, T2 + 7, "重建", "b", "start", "ink2")
    if true:
        row(tx, T1, true, r3)
        for k, v in ccf.items():
            s.text(tx + k * GX, T1 + 44, v, "b", "middle", DARK[true[k]])
    else:
        branch(tx, T1, r3)
        s.text(tx + 2 * GX + 26, T1 - 21, "0.53", "b", "start", "c2"); s.text(tx + 2 * GX + 26, T1 + 35, "0.15", "b", "start", "c3d")
    s.arrow(x0 + 32, T1 + 24, x0 + 32, T2 - 22, None, "ink2", 3.5, head=11)
    row(tx, T2, got, r3)
    if i == 0:
        bells(cx, 444, ((8, 74, 72, "c1"), (-8, 58, 72, "c2")))
    elif i == 1:
        bells(cx, 444, ((16, 84, 76, "c2"), (-34, 15, 40, "c3")))
    elif i == 2:
        s.text(cx, 340, "purity 1.0", "s", "middle", "ink2"); bells(cx, 386, ((38, 36, 34, "c2"), (-38, 36, 34, "c3")))
        s.text(cx, 418, "purity 0.3", "s", "middle", "ink2"); bells(cx, 464, ((10, 36, 58, "c2"), (-10, 36, 58, "c3")))
    else:                                              # the read that would tell siblings apart: small clone's SNV only (01)
        a, b, y = cx - 42, cx + 42, 420
        for sx, c in ((a, "c2"), (b, "c3")):
            s.circle(sx, y - 30, 9, c, "on", 1.5)
        s.raw(f'<line x1="{a - 45}" y1="{y}" x2="{b + 45}" y2="{y}" stroke="{GREEN}" stroke-width="5" stroke-linecap="round"/>')
        s.circle(a, y, 9, "on", "mut", 3); s.circle(b, y, 10, "mut")
        s.text(b + 56, y + 7, "01", "n", "start", "ink2")
    s.text(cx, 510, why, "h", "middle", "ink")

NOTES = (
    "這頁看 purity 低的時候，上一頁哪些樹分不好，分成四類。四格的樹都是 purity 0.3 排錯、purity 1.0 排對的例子，曲線是示意，橫軸是 VAF。"
    "前三類都是三群併成兩群，少了一個 clone。"
    "第一類是 CCF 太接近，圖上主幹是 1.00、第二群是 0.93，分不開就併成一群。"
    "第二類是小 clone，圖上黃色那群只有 31 個 SNV。CCF 差得不少，但是 SNV 太少，被大的那群蓋過去。"
    "第三類是 CCF 差中等，圖上是 0.37 和 0.22，SNV 數不少。每個 SNV 自己那條 HP 大約 20 條 read，purity 0.3 時只有大約 6 條來自腫瘤，兩群的 VAF 差也縮成原本的 0.3 倍，所以 purity 1.0 分得開，0.3 就疊在一起。"
    "第四類群數是對的，錯在樹形：兄弟被排成父子。要證明是兄弟，要有只帶小群突變的 read，也就是 01，這裡一條都沒有。"
    "每個 purity 只模擬一次，分類是看過結果才分的，所以這頁是說明錯在哪裡，不是檢定。"
)

write_page("purity-left", page("purity-left", "purity 低的時候分不好的樹", s, notes=NOTES))
