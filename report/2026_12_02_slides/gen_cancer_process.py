"""12-02 deck page 7 (cancer-process, appendix): where the mutations carried by the MRCA come from (示意).

One picture, no numbers. Left: three mutation sources in three rows, each one SVG icon whose SIZE stands for how
much it adds to the MRCA (relative, not measured): ageing = hourglass (large), environment = sun + cigarette
(medium, two small icons), chemotherapy = capsule pill (small). Next to each icon a base-change pictogram: a row of
base boxes, the mutated box red, an arrow, the changed boxes with the new letter red (ICONS.md, user 2026-11-28).
Base changes follow the COSMIC v3.2 signature matrix (MutationalPatterns 3.4.1 get_known_signatures):
ageing SBS1 (C>T at NCG) CG->TG; UV SBS7a (C>T at TCN/CCN) TC->TT; tobacco SBS4 (C>A at CCN) CC->CA;
platinum SBS31 (C>T at CCC/CCT) CC->CT.
Each source sends red stars (somatic SNV) into the MRCA: 4 / 3 / 1. Centre: MRCA circle (main clone) holding the
8 stars. Right: MRCA splits into two subclones (deck c1, c2), each with its own new stars (subclonal).
Only text on the figure: 老化, 環境, 化療, MRCA, subclone, and the base letters A/C/G/T (user 2026-11-28).
User 2026-11-28 removed the 突變特徵 (DNA helix) source: a signature is not a source parallel to ageing etc.
Background for the notes: HG008 platinum signature truncal only, lab_report/hg008_tree/
2026-11-26_hg008_signature_batch/README.md (truncal SBS31+SBS35 = 0.202+0.146, private 0+0).
Previous versions: scratchpad gen_cancer_process.before_icons.py, gen_cancer_process.before_bases.py.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 516
s = S("cancer-process", W, H)

STAR = "#D23A2E"
MX, MY, MR = 790, 250, 108        # MRCA
SUB = [(1100, 118, "c1"), (1100, 372, "c2")]
SR = 62                           # subclone radius


def g(x, y, k, body):
    s.raw(f'<g transform="translate({x:.1f},{y:.1f}) scale({k})">{body}</g>')


# Icons: drawn in a 100-unit box centred on (0, 0), then scaled. Hex colours, no text. --------------------------------
HOURGLASS = (
    '<rect x="-44" y="-62" width="88" height="10" rx="4" fill="#8B5E3C"/>'
    '<rect x="-44" y="52" width="88" height="10" rx="4" fill="#8B5E3C"/>'
    '<rect x="-40" y="-52" width="5" height="104" fill="#8B5E3C"/>'
    '<rect x="35" y="-52" width="5" height="104" fill="#8B5E3C"/>'
    '<path d="M-30,-52 L30,-52 C30,-20 6,-10 4,0 C6,10 30,20 30,52 L-30,52 C-30,20 -6,10 -4,0 C-6,-10 -30,-20 -30,-52 Z" '
    'fill="#EAF3F7" stroke="#6F7F76" stroke-width="2.5"/>'
    '<path d="M-17,-26 L17,-26 C12,-16 5,-10 0,-4 C-5,-10 -12,-16 -17,-26 Z" fill="#D8A31E"/>'
    '<line x1="0" y1="-4" x2="0" y2="38" stroke="#D8A31E" stroke-width="2"/>'
    '<path d="M-27,50 C-22,34 -10,28 0,26 C10,28 22,34 27,50 Z" fill="#D8A31E"/>'
)

PILL = ('<g transform="rotate(-35)">'
        '<path d="M0,-17 L-30,-17 A17,17 0 0 0 -30,17 L0,17 Z" fill="#7B2D4E"/>'
        '<path d="M0,-17 L30,-17 A17,17 0 0 1 30,17 L0,17 Z" fill="#FFFFFF"/>'
        '<rect x="-47" y="-17" width="94" height="34" rx="17" fill="none" stroke="#5A6A62" stroke-width="2.5"/>'
        '<path d="M-36,-9 L-18,-9" stroke="#FFFFFF" stroke-width="4" stroke-linecap="round" opacity="0.55"/>'
        '</g>')


# Base-change pictogram --------------------------------------------------------------------------------------------
BOX, GAP, ARW = 42, 6, 54          # box side, gap between boxes, arrow length
PALE = "#FBE3E0"


def base_row(x, y, before, after, mut):
    """Boxes `before` at x (left edge), arrow, boxes `after`; box index `mut` is the changed base. Returns right x."""
    def boxes(x0, seq, red_letter):
        for i, ch in enumerate(seq):
            bx = x0 + i * (BOX + GAP)
            hit = i == mut
            fill = PALE if hit and not red_letter else "#FFFFFF"
            stroke = STAR if hit else "#8A9A91"
            s.raw(f'<rect x="{bx:.1f}" y="{y - BOX / 2:.1f}" width="{BOX}" height="{BOX}" rx="6" '
                  f'style="fill:{fill};stroke:{stroke};stroke-width:{4 if hit else 2}"/>')
            col = "mut" if hit and red_letter else "ink"
            s.raw(f'<g transform="translate({bx + BOX / 2:.1f},{y + 10.5:.1f}) scale(1.6)">'
                  f'<text x="0" y="0" class="n" text-anchor="middle" style="fill:var(--{col})">{ch}</text></g>')
        return x0 + len(seq) * (BOX + GAP) - GAP
    x1 = boxes(x, before, False)
    s.arrow(x1 + 10, y, x1 + ARW - 8, y, c="ink2", sw=3.5, head=13)
    return boxes(x1 + ARW, after, True)


def sun():
    rays = "".join(
        f'<line x1="{27 * math.cos(a):.1f}" y1="{27 * math.sin(a):.1f}" '
        f'x2="{39 * math.cos(a):.1f}" y2="{39 * math.sin(a):.1f}" '
        'stroke="#E8A317" stroke-width="5" stroke-linecap="round"/>'
        for a in [i * math.pi / 4 for i in range(8)])
    return rays + '<circle cx="0" cy="0" r="21" fill="#F2B632"/>'


CIG = ('<g transform="translate(-8,8) rotate(-16)">'
       '<rect x="-42" y="-7.5" width="66" height="15" rx="2" fill="#FFFFFF" stroke="#8A9A91" stroke-width="1.5"/>'
       '<rect x="-42" y="-7.5" width="20" height="15" rx="2" fill="#C99A5B"/>'
       '<rect x="24" y="-7.5" width="8" height="15" fill="#9AA3AE"/>'
       '<rect x="31" y="-7.5" width="5" height="15" rx="2" fill="#E8A317"/>'
       '</g>'
       '<path d="M30,-8 C24,-16 36,-22 30,-30 C25,-37 33,-42 29,-48" fill="none" stroke="#9AA3AE" '
       'stroke-width="3.5" stroke-linecap="round"/>')

# Rows: name label, icons (centre, scale, svg, base change), star count ---------------------------------------------
LX, IX, BX = 44, 150, 236           # label centre x, icon centre x, base pictogram left x
ROWS = [
    ("老化", 88, [((IX, 88), 1.3, HOURGLASS, ("CG", "TG", 0))], 4),
    ("環境", 280, [((IX, 240), 0.95, sun(), ("TC", "TT", 1)),
                  ((IX, 330), 0.95, CIG, ("CC", "CA", 1))], 3),
    ("化療", 448, [((IX, 448), 0.62, PILL, ("CC", "CT", 1))], 1),
]
RIM = MR + 10
JX = 520                             # where a row's line starts (environment's two lines join here)


def head(end, a):
    hd = 16
    bx, by = end[0] - hd * math.cos(a), end[1] - hd * math.sin(a)
    s.poly([end, (bx + hd * .55 * math.sin(a), by - hd * .55 * math.cos(a)),
            (bx - hd * .55 * math.sin(a), by + hd * .55 * math.cos(a))], "panel3")


for name, ly, icons, n in ROWS:
    rights = []
    for (cx, cy), k, svg, (b, a, m) in icons:
        g(cx, cy, k, svg)
        rights.append((base_row(BX, cy, b, a, m), cy))
    if len(rights) > 1:               # environment: two short lines join into one
        for rx, ry in rights:
            s.path(f"M{rx + 14:.1f},{ry:.1f} Q{JX - 20:.1f},{ry:.1f} {JX:.1f},{ly:.1f}", c="panel3", sw=4)
        sx, sy = JX, ly
    else:
        sx, sy = rights[0][0] + 14, rights[0][1]
    s.text(LX, ly + 8, name, "h", "middle", "ink")
    ang = math.atan2(sy - MY, -2.2 * MR)          # rim point facing the row
    end = (MX + RIM * math.cos(ang), MY + RIM * math.sin(ang))
    ctrl = ((sx + end[0]) / 2 + 10, sy)
    s.path(f"M{sx:.1f},{sy:.1f} Q{ctrl[0]:.1f},{ctrl[1]:.1f} {end[0]:.1f},{end[1]:.1f}", c="panel3", sw=4)
    head(end, math.atan2(end[1] - ctrl[1], end[0] - ctrl[0]))
    for i in range(n):
        u = 0.5 if n == 1 else 0.22 + 0.5 * i / (n - 1)
        x = (1 - u) ** 2 * sx + 2 * (1 - u) * u * ctrl[0] + u * u * end[0]
        y = (1 - u) ** 2 * sy + 2 * (1 - u) * u * ctrl[1] + u * u * end[1]
        s.star(x, y, 14)

# MRCA (main clone) with all 8 inherited stars ------------------------------------------------------------------------
s.circle(MX, MY, MR, "on", "ink", 4)
for r, cnt in enumerate([3, 3, 2]):
    y = MY - 38 + r * 38
    for j in range(cnt):
        s.star(MX + (j - (cnt - 1) / 2) * 44, y, 15)
s.text(MX, MY + MR + 44, "MRCA", "big", "middle", "ink")

# subclones -----------------------------------------------------------------------------------------------------------
for x, y, col in SUB:
    a = math.atan2(y - MY, x - MX)
    x0, y0 = MX + (MR + 10) * math.cos(a), MY + (MR + 10) * math.sin(a)
    x1, y1 = x - (SR + 12) * math.cos(a), y - (SR + 12) * math.sin(a)
    s.arrow(x0, y0, x1, y1, c="ink2", sw=5, head=18)
    s.circle(x, y, SR, col, None, op=0.22)
    s.circle(x, y, SR, None, col, 5)
    for j in range(2):
        s.star(x + (j - 0.5) * 34, y, 13)
    s.text(x, y + SR + 36, "subclone", "h", "middle", "ink")

TITLE = "累積到 MRCA 的突變從哪裡來"
NOTES = ("這頁是示意。三種來源的突變，都會累積到 MRCA 上，也就是所測癌細胞的共同祖先。"
         "圖示的大小只表示相對多寡，不是實測數字；紅星的數量也一樣。"
         "這三種都是 somatic 突變，不是 germline。"
         "老化和環境，例如吸菸、紫外線，在還沒癌化的正常細胞裡就開始累積，所以占得多。"
         "每個來源會留下特定的鹼基改變樣式，也就是突變特徵：老化是 CpG 裡的 C 變 T；"
         "紫外線是 TC、CC 裡的 C 變 T；吸菸是 C 變 A；platinum 化療是 CC 裡的 C 變 T。"
         "這些樣式來自 COSMIC v3.2 的簽名矩陣。"
         "化療是 HG008 的例子：truncal 有 platinum 突變特徵，private 沒有，這是實測，但是特例，不是每個腫瘤都有。"
         "MRCA 之後，兩個 subclone 各自再長出的新突變，算 subclonal，不算 truncal。")

write_page("cancer-process", page("cancer-process", TITLE, s, notes=NOTES))
