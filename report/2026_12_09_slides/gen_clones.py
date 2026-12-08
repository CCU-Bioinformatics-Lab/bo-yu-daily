"""12-09 deck page 2 (clones): each of the 8 HG008 clones grew from 1 single cell, so cells within a clone are the same;
each clone was sequenced on its own with PacBio Revio.

Facts (BRIEF.md "事實與來源"): NIST plated single cells at passage 14 (2024-07-18 culture -> clones 1, 2, 3) and at
passage 19 (2024-08-05 culture -> clones 4-8); README_HG008.md lines 150-200, clones/ folder names. Sequencing:
PacBio Revio (BCM_Revio_HG008T-<clone>_20260313). No depth on this page (source not found).
Clone numbers: 1=2D6 2=2E6 3=3E4 4=SC14 5=SC24 6=SC28 7=SC6 8=SC9. Cell colors are a demo (示意).
"""
import math

from slidekit import S, page, write_page, tag, dish, cellc, docfile, CLONE_COLORS, MIX, PICK_P14, PICK_P19

W, H = 1200, 500
s = S("clones", W, H)

# column centers: 3 clones under the passage-14 flask, a gap, 5 clones under the passage-19 flask
X = {1: 80, 2: 220, 3: 360, 4: 520, 5: 660, 6: 800, 7: 940, 8: 1080}

# layer 1: two NIST flasks with mixed cells (demo colors) -------------------------------------------------------------
DY, DH = 40, 84
tag(s, W - 78, 26, "示意", "demo")
for picks, label in [(PICK_P14, "NIST 培養瓶・第 14 代"), (PICK_P19, "NIST 培養瓶・第 19 代")]:
    x0, x1 = X[picks[0]] - 70, X[picks[-1]] + 70
    n_cols = int((x1 - x0 - 16) // 28)
    cells = [MIX[(i * 3 + i // n_cols) % len(MIX)] for i in range(2 * n_cols)]
    dish(s, x0, DY, x1 - x0, DH, cells, r=11)
    s.text((x0 + x1) / 2, 26, label, "b", "middle", "ink")

# layer 2: pick 1 cell per clone; layer 3: grow it into a clone of same-colored cells --------------------------------
CY = 196          # picked cell
KY = 304          # clone cluster center
for k, x in X.items():
    col = CLONE_COLORS[k]
    s.arrow(x, DY + DH + 6, x, CY - 22, c="ink2", sw=3, head=10)
    s.text(x + 10, 158, "挑", "s", "start", "ink2")
    cellc(s, x, CY, col, r=15)
    s.text(x + 22, CY + 7, "1 顆", "s", "start", "ink")
    s.arrow(x, CY + 19, x, KY - 38, c="ink2", sw=3, head=10)
    s.text(x + 10, 248, "培養", "s", "start", "ink2")
    cellc(s, x, KY, col, r=11)
    for j in range(6):
        a = math.pi / 6 + j * math.pi / 3
        cellc(s, x + 23 * math.cos(a), KY + 23 * math.sin(a), col, r=11)
    s.text(x, 366, f"{k} 號株", "b", "middle", "ink")
    docfile(s, x - 28, 380, w=56, h=66, band=[col])

# bottom line --------------------------------------------------------------------------------------------------------
s.text(W / 2, 486, "PacBio Revio ×8：每株各自定序", "b", "middle", "ink")

TITLE = "8 株：每株由 1 顆細胞長成，株內細胞相同"
NOTES = ("這頁講八株是怎麼來的。上面是 NIST 的兩個培養瓶，裡面的細胞混在一起，顏色只是示意。"
         "左邊是第 14 代，從裡面挑出 3 顆單一細胞，就是 1、2、3 號株；右邊是第 19 代，挑出 5 顆，就是 4 到 8 號株。"
         "每一顆細胞各自培養，長成一小群同顏色的細胞，所以同一株裡的細胞都一樣。"
         "最下面，每一株各自用 PacBio Revio 定序，總共 8 份定序資料。")

write_page("clones", page("clones", TITLE, s, notes=NOTES))
