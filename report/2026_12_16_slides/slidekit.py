"""Shared kit for the 12-16 deck (simulator vs CONIPHER; copied from 2026_12_09_slides): the learning site's drawing language on slides.

Figures are drawn with the site's `S` helper (cells are circles, chromosomes are bars, a mutation is a red
star) on a 1200 x H canvas, then shown 1664 px wide. CSS variables become fixed hex colors (F-4), and the
site's text classes become inline font sizes that stay >= 24 px after scaling.

Usage in a page script:
    from slidekit import S, page, write_page
    s = S("p9", 1200, 460); ...draw...
    write_page("p9-balance", page("p9-balance", eyebrow, title, s, caption, notes))
"""
import re
import sys
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITE = HERE.parents[1] / "research/literature/surveys/tumor_evolution_history_2026-11-05/site"
sys.path.insert(0, str(SITE))
import lib  # noqa: E402

# Text classes at slide size: 1200-wide canvas shown at 1664 px (x1.387), so 18 -> 25 px.
SIZES = {"t": 20, "s": 18, "h": 22, "b": 20, "n": 18, "big": 30}
lib.SIZES.update(SIZES)
S = lib.S
PROBLEMS = lib.PROBLEMS

# F-4 colors plus the site's light theme. dad/mom bars stand for HP1/HP2 on these slides.
COLORS = {
    "paper": "#FBFBF8", "panel": "#EEF2EF", "panel2": "#DFE6E1", "panel3": "#BCC7C0",
    "ink": "#1F2A37", "ink2": "#46574F", "mute": "#5A6A62", "line": "#D4DCD6", "line2": "#8A9A91",
    "read": "#D8DFDA", "normal": "#E3E8E4", "cellline": "#6F7F76", "fishline": "#FFFFFF",
    "dad": "#2C5F9E", "mom": "#D9772B", "hp1": "#2C5F9E", "hp2": "#D9772B",
    "hp1l": "#8FB3E0", "hp2l": "#F2B880", "unphased": "#9AA3AE",
    "mut": "#D23A2E", "star2": "#1A3A78", "star3": "#46574F",
    "c1": "#2EA57F", "c2": "#8456C4", "c3": "#D8A31E", "c4": "#2F8F6A", "c5": "#1E9BB8", "c6": "#C2497A",
    "drug": "#7B2D4E", "vessel": "#C2697B", "gene": "#2F8F6A", "hl": "#FBEEB4", "on": "#FFFFFF",
    "c3d": "#9A7212", "stok": "#2F8F6A", "stdis": "#8B5E3C", "stgap": "#6A6A86",
}
WEIGHT = {"h": 700, "b": 700, "big": 700}
FONT = "Noto Sans TC, Arial, sans-serif"
MONO = "JetBrains Mono, Courier New, monospace"

DECK_TITLE = "模擬器 diplosim 與 CONIPHER"
ORDER = ["arch", "validation-flow", "features", "hp-info", "read-pairs", "flow-features", "pairs-result", "hp-merged", "joint-model", "pair-cluster", "joint-left", "joint-flow", "joint-result", "joint-left8", "purity-sweep", "purity-left", "hp-cluster", "pair-rescue", "sim-richness", "conipher-vs-diplosim", "hp-result", "hp-gaps", "cn-result", "seg-result", "body-events", "event-trees", "second-event", "mut-loss", "multicopy-pairs"]
SECTIONS = {
 "arch": "研究架構",
 "two-data": "模擬器的兩種資料",
 "ccf-nested": "CCF 0.8 與 0.5 的套疊",
 "sc-tree": "演化樹與單細胞",
 "body-events": "癌細胞裡的事件",
 "event-trees": "事件放進演化樹",
 "conipher-vs-diplosim": "CONIPHER vs diplosim",
 "second-event": "第二次事件與 WGD 後丟失",
 "gain-timing": "SNV 在 gain 之前或之後",
 "read-pairs": "讀數配對",
 "mut-loss": "突變跟著拷貝一起消失",
 "multicopy-pairs": "多拷貝區的配對",
 "features": "模擬器特徵",
 "validation-flow": "驗證流程",
 "sim-richness": "模擬乾淨 vs 接近真實",
 "hp-result": "HP 分相：重建結果",
 "hp-gaps": "HP 分相：還沒解決的樹",
 "pairs-result": "上星期：HP 分群＋讀數配對排樹結果",
 "cn-result": "拷貝數區域：重建結果"
}

# Facts shared by all pages (sources in BRIEF.md).
CLONE_NO = {1: "2D6", 2: "2E6", 3: "3E4", 4: "SC14", 5: "SC24", 6: "SC28", 7: "SC6", 8: "SC9"}
PICK_P14 = [1, 2, 3]          # NIST culture 2024-07-18, single cells plated at passage 14
PICK_P19 = [4, 5, 6, 7, 8]    # NIST culture 2024-08-05, single cells plated at passage 19
# Mean autosome coverage per clone (NIST FTP README_BCM_Revio_HG008T-<clone>_20260313.md, 'Alignment QC', read 2026-12-03).
CLONE_MEAN_DEPTH = {1: 31, 2: 38, 3: 47, 4: 43, 5: 32, 6: 40, 7: 43, 8: 43}
# Mean coverage (Cramino, GRCh38) from each NIST FTP README "Tumor coverage statement" (read 2026-12-03).
# File-name depths 63x/54x/116x are diploid-region estimates (chr4 haploid mean x 2), not means.
BULK = [("ONT", "45×"), ("ONT ultra-long", "39×"), ("PacBio HiFi", "79×")]  # Liss lab batch 0823p23
# One color per clone (not F-3 HP colors, not SNV red).
CLONE_COLORS = {1: "#2EA57F", 2: "#8456C4", 3: "#D8A31E", 4: "#1E9BB8",
                5: "#C2497A", 6: "#8B5E3C", 7: "#6A6A86", 8: "#7A8B2E"}
# A mixed culture (示意): cells of several clones; generic shades, not the 8 clone colors.
MIX = ["#2EA57F", "#8456C4", "#D8A31E", "#1E9BB8", "#C2497A"]


def svg_markup(s, label, max_h=None):
    """The site SVG with hex colors and inline fonts, sized to the slide."""
    raw = s.svg(label)
    raw = re.sub(r"var\(--([a-z0-9]+)\)", lambda m: COLORS[m.group(1)], raw)

    def fix_text(m):
        attrs = m.group(1)
        cls = re.search(r'class="(\w+)"', attrs).group(1)
        size, weight = SIZES[cls], WEIGHT.get(cls, 400)
        fam = MONO if cls == "n" else FONT
        fill = re.search(r"fill:(#[0-9A-Fa-f]{6})", attrs)
        color = fill.group(1) if fill else (COLORS["ink2"] if cls == "s" else COLORS["ink"])
        attrs = re.sub(r'\s*class="\w+"', "", attrs)
        attrs = re.sub(r'\s*style="fill:#[0-9A-Fa-f]{6}"', "", attrs)
        return f'<text{attrs} font-family="{fam}" font-size="{size}" font-weight="{weight}" fill="{color}">'
    raw = re.sub(r"<text([^>]*)>", fix_text, raw)
    width = 1664
    height = round(width * s.h / s.w)
    if max_h and height > max_h:  # leave room for a visible title (user 2026-12-12)
        height = max_h
        width = round(height * s.w / s.h)
    raw = raw.replace("<svg ", f'<svg width="{s.w}" height="{s.h}" style="width:{width}px; height:{height}px{"; align-self:center" if width < 1664 else ""}" ', 1)
    if len(raw.encode()) > 52_000:
        PROBLEMS.append(f"{s.name}: svg {len(raw.encode())} bytes > 52 KB")
    return raw


NO_EYEBROW = set(ORDER)  # user 2026-12-12: pure pictures, no text
# user 2026-12-12: from the HP page on, each page shows the feature name from the overview page as its title
FEATURE_TITLE = {"purity-left": "purity 低的時候分不好的樹", "purity-sweep": "聯合分群＋聯合排樹：不同 purity 的重建結果", "hp-info": "HP 分相：HP1-1、HP2-1 的資訊已經包含在內", "joint-left8": "聯合分群＋聯合排樹後還沒解決的", "joint-flow": "驗證流程：聯合分群＋聯合排樹", "joint-result": "聯合分群＋聯合排樹：重建結果", "joint-left": "聯合分群＋read_pair 排樹後還沒解決的", "joint-model": "這星期：HP 和讀數配對一起分群", "flow-features": "驗證流程：加上 HP 分相和讀數配對", "ccf-gap": "HP 分相：CCF 差太小就分不開", "hp-cluster": "HP 分相：怎麼分群", "hp-merged": "HP 分群＋讀數配對排樹分不好的樹", "validation-flow": "模擬和重建的驗證流程", "conipher-vs-diplosim": "HP 分相", "hp-result": "HP 分相：重建結果",
 "hp-gaps": "HP 分相：還沒解決的樹", "limit-1p1": "1+1 只有 SNV：分群和樹形都到資料上限",
 "pairs-result": "上星期：HP 分群＋讀數配對排樹結果", "read-pairs": "讀數配對", "pairs-result": "上星期：HP 分群＋讀數配對排樹結果", "cn-result": "拷貝數區域：重建結果", "seg-result": "拷貝數區域：分群加入拷貝數狀態", "body-events": "拷貝數事件",
                 "event-trees": "拷貝數事件", "second-event": "第二次事件", "mut-loss": "突變消失",
                 "multicopy-pairs": "多拷貝配對", "pair-cluster": "聯合分群:hp分相加上讀數配對一起分群", "pair-rescue": "讀數配對：9 棵救回 6 棵，剩 3 棵分不開"}
NO_TITLE = set(ORDER) - {"features"} - set(FEATURE_TITLE)  # user 2026-12-12: overview page title 模擬器特徵
# feature badge in the top-right corner (user 2026-12-12: overview page + numbered features)
BADGE = {"purity-left": "②", "purity-sweep": "②", "hp-info": "①", "ccf-gap": "①", "conipher-vs-diplosim": "①", "hp-cluster": "①", "hp-merged": "②", "hp-result": "①", "hp-gaps": "①", "read-pairs": "②", "pairs-result": "②", "pair-cluster": "②", "pair-rescue": "②", "joint-model": "②", "joint-left": "②", "joint-left8": "②", "joint-result": "②", "second-event": "③", "mut-loss": "④", "multicopy-pairs": "⑤"}


def badge_html(pid):
    b = BADGE.get(pid)
    if not b:
        return ""
    return (f'<p style="position:absolute; top:40px; right:128px; width:72px; font-size:56px; font-weight:700; '
            f'line-height:1; text-align:right; color:#2C5F9E">{b}</p>')


def page(pid, title, s, caption="", notes="", label=None):
    """One slide: section label, title (the conclusion), the figure, at most one caption line, footer, notes."""
    n = ORDER.index(pid) + 1
    total = len(ORDER)
    h2 = "" if pid in NO_TITLE else ('<h2 style="font-family:\'Noto Serif TC\', Georgia, serif; font-size:50px; font-weight:700; '
                                      f'line-height:1.18; color:#1F2A37">{escape(FEATURE_TITLE.get(pid, title))}</h2>')
    cap = (f'<p style="font-size:30px; line-height:1.35; color:#46574F">{escape(caption)}</p>' if caption else "")
    return f"""<section id="{pid}" style="background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; gap:18px; padding:88px 128px 150px">
{"" if pid in NO_EYEBROW else f'<p style="font-size:24px; font-weight:700; letter-spacing:2px; color:#2C5F9E">{escape(SECTIONS[pid])}</p>'}
{h2}
{svg_markup(s, label or title, None if pid in NO_TITLE else 765)}
{cap}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; flex-direction:row; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">{escape(DECK_TITLE)}</p>
<p style="font-size:24px; color:#5A6A62">{n} / {total}</p>
</div>
{badge_html(pid)}
<aside>{escape(notes)}</aside>
</section>
"""


def write_page(pid, html):
    out = HERE / "project" / "slides" / f"{pid}.html"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print("wrote", out.name, "problems so far:", len(PROBLEMS))
    for p in PROBLEMS:
        print("  ", p)


# Small shared pictograms ------------------------------------------------------------

def tag(s, x, y, text, kind="real"):
    """A pill: 實際結果 / 示意 / 推論 / 文獻整理 (E-1)."""
    col = {"real": "c4", "demo": "line2", "infer": "stdis", "lit": "star2"}[kind]
    w = lib.width(text, SIZES["s"]) + 24
    s.rect(x, y - 21, w, 30, None, col, r=15, sw=2)
    s.text(x + w / 2, y, text, "s", "middle", col)
    return w


def dish(s, x, y, w, h, cells, r=11, label=None):
    """A culture flask/dish: rounded box with cells inside. cells = list of hex colors, laid out in a grid."""
    s.rect(x, y, w, h, "on", "line2", r=18, sw=2.5)
    cols = max(1, int((w - 16) // (2 * r + 6)))
    for i, c in enumerate(cells):
        cx = x + 14 + r + (i % cols) * (2 * r + 6)
        cy = y + 14 + r + (i // cols) * (2 * r + 6)
        s.raw(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" fill="{c}" stroke="#6F7F76" stroke-width="1.5"/>')
    if label:
        s.text(x + w / 2, y + h + 28, label, "s", "middle", "ink2")


def cellc(s, x, y, color, r=12):
    """One cell in a fixed hex color."""
    s.raw(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}" stroke="#6F7F76" stroke-width="1.5"/>')


def docfile(s, x, y, w=70, h=86, fill="#FFFFFF", stroke="#46574F", band=None):
    """A file icon (ICONS.md 檔案): page with a folded corner; optional colored band(s) inside = what the reads come from."""
    f = 18
    s.raw(f'<path d="M{x},{y} h{w-f} l{f},{f} v{h-f} h{-w} z" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')
    s.raw(f'<path d="M{x+w-f},{y} v{f} h{f}" fill="none" stroke="{stroke}" stroke-width="2"/>')
    if band:
        n = len(band)
        for i, c in enumerate(band):
            bw = (w - 16) / n
            s.raw(f'<rect x="{x+8+i*bw:.1f}" y="{y+h-26}" width="{bw:.1f}" height="14" fill="{c}"/>')
