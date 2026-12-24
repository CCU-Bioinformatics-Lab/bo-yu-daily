"""Page 4 (features): the two long-read features of the simulator used in this deck (BRIEF 特徵總覽頁).

User comment 2026-12-19: 「改成剩下hp phasing和read-pair，也保留中文版本」 -> features 3-5 and the grey copy-number box
removed (older version: git history and live_backup/2026-12-19), each box has the English name with the Chinese one below.
Numbers 1 and 2 match the slidekit BADGE on the feature pages.
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 450
s = S("features", W, H)
GAP, BW = 24, 588
IY = 200          # icon centre line


def icon_hp(cx):
    """One cell with a SNV on each haplotype."""
    cx -= 40
    icons.hp_cell(s, cx, IY, 104, [("hp1", []), ("hp2", [])], 148, 24, 64, sw=5)
    icons.star_on_bar(s, cx - 26, IY - 32, 24, "mut", dy=1, sw=2)
    icons.star_on_bar(s, cx + 28, IY + 32, 24, "c5", dy=1, sw=2)
    s.text(cx + 120, IY - 21, "HP1", "big", "start", "hp1")
    s.text(cx + 120, IY + 43, "HP2", "big", "start", "hp2")


def icon_pair(cx):
    """One read covering two SNV sites, with the alt / ref legend (ICONS.md)."""
    y = IY - 30
    s.line(cx - 170, y, cx + 170, y, "ink", 7)
    icons.read_dot(s, cx - 80, y, True, 22)
    icons.read_dot(s, cx + 80, y, False, 22)
    ly = IY + 60
    icons.read_dot(s, cx - 80, ly, True, 11); s.text(cx - 56, ly + 10, "alt", "big", "start", "ink")
    icons.read_dot(s, cx + 34, ly, False, 11); s.text(cx + 58, ly + 10, "ref", "big", "start", "ink")


for k, (icon, en, zh) in enumerate(((icon_hp, "HP phasing", "HP 分相"), (icon_pair, "Read-pair", "讀數配對"))):
    x = k * (BW + GAP)
    s.rect(x, 8, BW, H - 16, "panel", r=14)
    icons.badge(s, x + 50, 50, k + 1)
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

# caption 都已加上 HP1… was removed by the user online (2026-12-19)
write_page("features", page("features", TITLE, s, notes=NOTES))
