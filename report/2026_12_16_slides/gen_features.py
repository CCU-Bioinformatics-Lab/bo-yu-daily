"""Page 4 (features): the two long-read features of the simulator used in this deck (BRIEF 特徵總覽頁).

User comment 2026-12-19: 「改成剩下hp phasing和read-pair，也保留中文版本」 -> features 3-5 and the grey copy-number box
removed (older version: git history and live_backup/2026-12-19), each box has the English name with the Chinese one below.
Numbers 1 and 2 match the slidekit BADGE on the feature pages.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 450
s = S("features", W, H)
GAP, BW = 24, 588
IY = 200          # icon centre line


def starpts(x, y, r):
    return [(x + (r if i % 2 == 0 else r * .45) * math.cos(-math.pi / 2 + i * math.pi / 5),
             y + 1 + (r if i % 2 == 0 else r * .45) * math.sin(-math.pi / 2 + i * math.pi / 5)) for i in range(10)]


def ostar(x, y, r, fill="mut"):
    """Star with a white outline so it stays visible on a coloured HP bar (pages 4, 9)."""
    s.poly(starpts(x, y, r), fill, "on", 2)


def site(x, y, on, r):
    """Read-pair glyph dot: solid red = alt, hollow red circle = ref (page 8)."""
    if on:
        s.circle(x, y, r + 1, "mut")
    else:
        s.circle(x, y, r, "on", "mut", 2.5)


def number(cx, k):
    """Circled number, same as the corner badge on the feature page."""
    s.circle(cx, 50, 25, "on", "hp1", 3.5)
    s.text(cx, 61, str(k), "big", "middle", "hp1")


def icon_hp(cx):
    """One cell with a SNV on each haplotype."""
    cx -= 40
    s.circle(cx, IY, 104, "on", "c1", 5)
    s.bar(cx - 74, IY - 32, 148, "hp1", 24)
    s.bar(cx - 74, IY + 32, 148, "hp2", 24)
    ostar(cx - 26, IY - 32, 24, "mut")
    ostar(cx + 28, IY + 32, 24, "c5")
    s.text(cx + 120, IY - 21, "HP1", "big", "start", "hp1")
    s.text(cx + 120, IY + 43, "HP2", "big", "start", "hp2")


def icon_pair(cx):
    """One read covering two SNV sites, with the alt / ref legend (ICONS.md)."""
    y = IY - 30
    s.line(cx - 170, y, cx + 170, y, "ink", 7)
    site(cx - 80, y, True, 22)
    site(cx + 80, y, False, 22)
    ly = IY + 60
    site(cx - 80, ly, True, 11); s.text(cx - 56, ly + 10, "alt", "big", "start", "ink")
    site(cx + 34, ly, False, 11); s.text(cx + 58, ly + 10, "ref", "big", "start", "ink")


for k, (icon, en, zh) in enumerate(((icon_hp, "HP phasing", "HP 分相"), (icon_pair, "Read-pair", "讀數配對"))):
    x = k * (BW + GAP)
    s.rect(x, 8, BW, H - 16, "panel", r=14)
    number(x + 50, k + 1)
    icon(x + BW / 2)
    s.text(x + BW / 2, 364, en, "big", "middle", "ink")
    s.text(x + BW / 2, 406, zh, "big", "middle", "mute")

TITLE = "模擬器特徵"
NOTES = ("這頁是總覽：模擬器用到的兩個 long read 特徵，後面頁面右上角的圓圈編號一和二就對應這裡。"
         "第一個是 HP phasing，中文叫 HP 分相：每個 SNV 會落在 HP1 或 HP2 其中一條上，圖裡紅星在 HP1，青色星在 HP2。"
         "第二個是 read-pair，中文叫讀數配對：一條 read 夠長，同時蓋到兩個 SNV，就能看它們是不是一起出現。"
         "實心紅點是 alt，代表這條 read 帶這個突變；空心紅圈是 ref，代表沒有帶。"
         "這兩個特徵都已經加上 HP 資訊：HP1、HP2 是沒帶突變的 read，HP1-1、HP2-1 是帶突變的 read。"
         "接下來先講 HP 分相，再講讀數配對。")

CAPTION = "都已加上 HP1、HP2、HP1-1、HP2-1 等 HP 資訊"
html = page("features", TITLE, s, CAPTION, notes=NOTES)
small, large = "font-size:30px; line-height:1.35; color:#46574F", "font-size:34px; font-weight:700; line-height:1.35; text-align:center; color:#1F2A37"
assert html.count(small) == 1
write_page("features", html.replace(small, large))
