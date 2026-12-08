"""12-02 deck page 11 (sim-improve): diplosim improvements, two sketches, no explanatory text (user 2026-11-30).

User: 「11頁標題大概寫diplosim的模擬改進，左邊畫truncl比例是有一定的範圍，不是固定值，右邊畫依照truncl比例，
sublones數量也跟著調整，不該隨著clone數量固定了，一樣畫示意圖就好，不要有文字」.
Left: ratio axis 0-1. Top row = now: one fixed point at 0.5, crossed out. Bottom row = proposal: the band
0.37-0.90 (PCAWG P10-P90, same numbers as page 6) with several sampled points inside.
Right: three rows, truncal ratio 0.8 / 0.5 / 0.3 -> main clone with 8 / 5 / 3 stars -> 1 / 2 / 3 subclones
(same look as pages 5 and 9: white main clone, red stars, c1/c2/c3 subclones).
Only text on the figure: numbers. These are candidate changes for the meeting (M1), not decisions; notes say so.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 500
s = S("sim-improve", W, H)

# left: fixed 0.5 -> range 0.37-0.90 ---------------------------------------------------------------------------------
AX0, AX1 = 40, 540


def X(v):
    return AX0 + (AX1 - AX0) * v


def axis(y):
    s.line(AX0, y, AX1, y, c="ink2", sw=3)
    for v in (0, 0.5, 1):
        s.line(X(v), y - 8, X(v), y + 8, c="ink2", sw=3)
        s.text(X(v), y + 58, f"{v:g}", "n", "middle", "ink2")


Y_OLD, Y_NEW = 130, 360
axis(Y_OLD)
s.circle(X(0.5), Y_OLD, 18, "ink2", "on", 3)
for sgn in (1, -1):                                   # red cross over the fixed value
    s.line(X(0.5) - 30, Y_OLD - 30 * sgn, X(0.5) + 30, Y_OLD + 30 * sgn, c="mut", sw=7)

s.arrow(X(0.5), Y_OLD + 82, X(0.5), Y_NEW - 66, c="ink2", sw=5, head=16)

axis(Y_NEW)
s.rect(X(0.37), Y_NEW - 26, X(0.90) - X(0.37), 52, "hl", "c3", r=10, sw=2)
for v in (0.42, 0.55, 0.63, 0.71, 0.78, 0.86):        # sampled values inside the range (illustrative)
    s.circle(X(v), Y_NEW, 11, "c3", "on", 3)
for v in (0.37, 0.90):
    s.text(X(v), Y_NEW - 42, f"{v:.2f}", "h", "middle", "ink")

# divider ------------------------------------------------------------------------------------------------------------
s.line(600, 20, 600, 480, c="line", sw=3)

# right: ratio sets the number of subclones --------------------------------------------------------------------------
MX, MR, SR = 790, 46, 24
SUB_X = 960
COLS = ["c1", "c2", "c3"]
ROWS = [(85, 0.8, 8, 1), (250, 0.5, 5, 2), (415, 0.3, 3, 3)]


def star_grid(cx, cy, n):
    per_row = 3 if n > 4 else n
    rows = math.ceil(n / per_row)
    k = 0
    for r in range(rows):
        m = min(per_row, n - k)
        for j in range(m):
            s.star(cx + (j - (m - 1) / 2) * 23, cy + (r - (rows - 1) / 2) * 22, 10)
        k += m


for y, ratio, nstar, nsub in ROWS:
    s.raw(f'<g transform="translate(675,{y + 14}) scale(1.5)">'
          f'<text x="0" y="0" class="big" text-anchor="middle">{ratio:.1f}</text></g>')
    s.circle(MX, y, MR, "on", "ink", 4)
    star_grid(MX, y, nstar)
    for j in range(nsub):
        sx, sy = 920 + j * 64, y                      # subclones side by side in one row
        # no arrows or lines (user 2026-11-30: no evidence the ratio drives the tree; 「畫幾個subclones就好」)
        s.circle(sx, sy, SR, COLS[j], None, op=0.22)
        s.circle(sx, sy, SR, None, COLS[j], 4)
        s.star(sx, sy, 11)
    s.raw(f'<g transform="translate(1120,{y + 14}) scale(1.5)">'
          f'<text x="0" y="0" class="big" text-anchor="middle">{nsub}</text></g>')

TITLE = "diplosim 的模擬改進"
NOTES = ("這頁是給週會討論的候選改法，還沒決定，也還沒實作；圖是示意，數字不是模擬結果。"
         "左邊：現在 truncal 比例固定 0.5，這只是 CONIPHER 的預設值，沒有生物依據。"
         "改成每次模擬在 0.37 到 0.90 之間隨機亂數產生一個值，這是 PCAWG 的 P10 到 P90，和第 6 頁同一組數字。"
         "右邊：現在 clone 數固定 3 個，所以模擬不會出現第 10 頁看到的趨勢，也就是 subclone 越多、truncal 比例越低。"
         "改成 subclone 數也會變，而且和比例一起變，像真實資料那樣：比例高的例子畫 1 個 subclone，比例低的畫 3 個。這裡只畫兩者一起出現，沒有畫誰造成誰，因為沒有證據說比例會決定演化樹。"
         "一種做法是讓 clone 數變動，並固定每個 subclone 的突變數，這樣負相關會自然出現，不需要額外的連動參數。"
         "要注意：真實資料的比例是 bulk 觀測值，通常偏高；模擬器設的是真值。"
         "要比較，必須用同一套流程重建模擬資料，再比重建結果。第 10 頁的相關也不代表因果。")

write_page("sim-improve", page("sim-improve", TITLE, s, notes=NOTES))
