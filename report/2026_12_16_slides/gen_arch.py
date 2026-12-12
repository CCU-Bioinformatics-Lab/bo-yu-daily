"""12-16 deck page 1 (arch): the abstract research architecture, pure picture.

模擬器 -> true 3-clone tree (top) and a bulk sequencing file with HP1/HP2 bands (bottom);
bulk file -> 重建軟體 -> reconstructed tree; reconstructed tree <-> true tree (比對 ✓).
Tree shape = report/tree_recon_basics/gen_isa.py tree() (normal -> clone 1 -> clones 2, 3), scaled down,
stars inside nodes coloured by the clone where the SNV arose (BRIEF.md ISA exception). See BRIEF.md P1.
"""
from slidekit import S, page, write_page, docfile, COLORS

W, H = 1200, 600
s = S("arch", W, H)
R = 30
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}
ARW = dict(c="ink2", sw=5, head=16)


def tree(x0, yc):
    """Normal -> clone 1 -> {clone 2 (up), clone 3 (down)}; x0 = normal node centre."""
    nrm, c1, c2, c3 = (x0, yc), (x0 + 150, yc), (x0 + 300, yc - 72), (x0 + 300, yc + 72)
    s.line(nrm[0] + R, nrm[1], c1[0] - R, c1[1], "line2", 5)
    s.line(c1[0] + R * .8, c1[1] - R * .6, c2[0] - R, c2[1], "line2", 5)
    s.line(c1[0] + R * .8, c1[1] + R * .6, c3[0] - R, c3[1], "line2", 5)
    s.circle(*nrm, R, "normal", "cellline", 2)
    for (x, y), col, snvs in [(c1, "c1", (1,)), (c2, "c2", (1, 2)), (c3, "c3", (1, 3))]:
        s.circle(x, y, R, "on", col, 4)
        for j, k in enumerate(snvs):
            s.star(x + (j - (len(snvs) - 1) / 2) * 22, y, 10, SNVCOL[k])
    return c1, c2, c3


def box(x, y, w, h, label):
    s.rect(x, y, w, h, "panel", "ink2", r=18, sw=3)
    s.text(x + w / 2, y + h / 2 + 11, label, "big", "middle", "ink")


TX = 790          # normal-node x of both trees
YT, YB = 120, 460  # true tree row, reconstructed tree row

# simulator (left middle) ---------------------------------------------------------------------------------
box(30, 235, 200, 110, "模擬器")

# -> true tree (top)
s.path(f"M130 235 L130 {YT}", c="ink2", sw=5)
s.arrow(130, YT, TX - R - 14, YT, **ARW)
s.text(TX + 150, 30, "演化樹", "big", "middle", "ink")
top = tree(TX, YT)

# -> bulk sequencing file (bottom)
s.path(f"M130 345 L130 {YB}", c="ink2", sw=5)
s.arrow(130, YB, 252, YB, **ARW)
docfile(s, 262, YB - 75, w=120, h=150)
# reads inside the file: short bars, blue = from HP1, orange = from HP2
READS = [(0, 38, "hp1"), (46, 40, "hp2"), (14, 44, "hp2"), (64, 30, "hp1"), (4, 30, "hp1"),
         (40, 50, "hp2"), (20, 42, "hp1"), (68, 28, "hp2")]
for i, (dx, w, c) in enumerate(READS):
    s.bar(276 + dx, YB - 48 + (i // 2) * 22, w, c, 7)
s.text(296, YB + 56, "HP1", "s", "middle", "hp1")
s.text(350, YB + 56, "HP2", "s", "middle", "hp2")
s.text(322, YB + 112, "bulk 定序資料", "b", "middle", "ink")

# -> reconstruction software -> reconstructed tree
s.arrow(394, YB, 452, YB, **ARW)
box(462, YB - 55, 200, 110, "重建軟體")
s.arrow(674, YB, TX - R - 14, YB, **ARW)
bot = tree(TX, YB)

# compare: double arrow between the two trees, with check
CX = TX + 150
s.arrow(CX, (YT + YB) / 2, CX, YT + R + 12, **ARW)
s.arrow(CX, (YT + YB) / 2, CX, YB - R - 12, **ARW)
s.text(CX - 22, (YT + YB) / 2 + 11, "比對", "big", "end", "ink")
s.text(CX + 22, (YT + YB) / 2 + 13, "✓", "big", "start", "stok")

TITLE = "研究架構：模擬器產生演化樹與 bulk 資料，重建軟體從 bulk 資料重建演化樹再比對"
NOTES = ("這頁是研究架構。左邊的模擬器產生兩樣東西。"
         "往上是演化樹：灰色正常細胞，接著綠色 main clone，再分出紫色和黃色兩個 subclone；"
         "星星是 SNV，顏色代表在哪個 clone 發生，兩個 subclone 都帶著綠星，再各多一顆自己的。"
         "往下是 bulk 定序資料，很多細胞混在一起定序，read 分成藍色 HP1 和橘色 HP2。"
         "重建軟體只拿這份 bulk 資料，把演化樹重建回來，就是右下這棵。"
         "最後拿它和模擬器的真實演化樹比對，一樣就打勾。")

write_page("arch", page("arch", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
