"""12-02 deck page 9 (driver-matters): two sketches, no explanatory text (user 2026-11-28).

Left: main clone with 8 red stars -> 1 subclone (c1) with 2 new stars; 8 ÷ 10 = 0.8.
Right: main clone with 3 red stars -> 3 subclones (c1, c2, c3) with 2, 2, 3 new stars; 3 ÷ 10 = 0.3.
Same look as page 5 (truncal-def): large white circle, red stars, subclones in c1/c2/c3 with only their new stars.
Only text on the figure: main clone, subclone, the two formulas.
Basis (notes only): PCAWG, TCGA Raynaud, TRACERx421, Liu 2020 all show higher truncal fraction with fewer
subclones (rho about -0.55 to -0.80) [re-analysis]; research/literature/surveys/truncal_vs_subclones_2026-11-28/summary.md.
Previous version (driver / mutator + evidence strip): scratchpad gen_driver_matters.before_two.py.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 500
s = S("driver-matters", W, H)

TY = 190                       # tree row centre
MR, SR = 100, 50               # main clone, subclone radius
STAR, SSTAR = 21, 15


def main_clone(x, pts):
    s.circle(x, TY, MR, "on", "ink", 4)
    for dx, dy in pts:
        s.star(x + dx, TY + dy, STAR)
    s.text(x, TY + MR + 46, "main clone", "big", "middle", "ink")


def subclone(mx, x, y, col, n):
    ang = math.atan2(y - TY, x - mx)
    x1, y1 = mx + (MR + 12) * math.cos(ang), TY + (MR + 12) * math.sin(ang)
    x2, y2 = x - (SR + 16) * math.cos(ang), y - (SR + 16) * math.sin(ang)
    s.arrow(x1, y1, x2, y2, c="ink2", sw=5, head=16)
    s.circle(x, y, SR, col, None, op=0.22)
    s.circle(x, y, SR, None, col, 5)
    gap = 34 if n == 2 else 29
    for j in range(n):
        s.star(x + (j - (n - 1) / 2) * gap, y, SSTAR)


def formula(x, k):
    s.raw(f'<g transform="translate({x},{462}) scale(1.75)">'
          '<text x="0" y="0" class="big" text-anchor="middle">'
          f'<tspan style="fill:var(--mut)">{k}</tspan> ÷ 10 = 0.{k}</text></g>')


# left: high truncal fraction, 1 subclone ----------------------------------------------------------------------------
LM = 175
main_clone(LM, [(dx, -42) for dx in (-48, 0, 48)] + [(dx, 4) for dx in (-48, 0, 48)] + [(-24, 50), (24, 50)])
subclone(LM, 455, TY, "c1", 2)
s.text(455, TY + SR + 38, "subclone", "h", "middle", "ink")
formula(300, 8)

# divider ------------------------------------------------------------------------------------------------------------
s.line(600, 20, 600, 480, c="line", sw=3)

# right: low truncal fraction, 3 subclones ---------------------------------------------------------------------------
RM = 775
main_clone(RM, [(-48, 0), (0, 0), (48, 0)])
for y, col, n in [(80, "c1", 2), (190, "c2", 2), (300, "c3", 3)]:
    subclone(RM, 1055, y, col, n)
s.text(1055, 300 + SR + 38, "subclone", "h", "middle", "ink")
formula(900, 3)

TITLE = "truncal 比例 vs subclone 數"
NOTES = ("這是示意，數字不是實測。"
         "左邊 truncal 比例高，0.8，只有 1 個 subclone；右邊比例低，0.3，有 3 個 subclone。"
         "4 個公開資料集都有這個整體趨勢：PCAWG、TCGA Raynaud、TRACERx421、Liu 2020。"
         "比例越高，subclone 越少，相關係數約負 0.55 到負 0.80。這是我們的再分析。"
         "這是相關，不是因果。重建方法、算術本身、生物上的 sweep 都能產生這個趨勢，目前分不開。"
         "個別腫瘤有例外：例如 PCAWG 只有 1 個 subclone 的腫瘤，比例的 P10 到 P90 是 0.46 到 0.89。")

write_page("driver-matters", page("driver-matters", TITLE, s, notes=NOTES))
