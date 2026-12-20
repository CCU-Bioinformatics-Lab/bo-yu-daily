"""12-16 deck page pair-rescue (user 2026-12-19: 「在第八頁的後面加上HP 加 read-pair 分群的9 棵解決 6 棵結果，並且說明剩下沒解決的樹長甚麼樣子，
一樣圖片表示，不要文字」). The 9 trees of page hp-merged, clustered with HP + read pairs in one model.

Source: lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads (no read errors, counts and pairs from the same reads, reads simulated
5 times; solved = clone count right in >= 3 of 5). Solved 34 60 (5/5), 25 4 (4/5), 42 39 (3/5); not solved 10 (2/5), 24 28 (0/5).
Clusters only, no tree edges: tree shape was NOT scored (user 2026-12-19). The 3 unsolved ones, true clusters -> result, with the reads over the two clones (示意):
  28 no read spans both clones | 24 spanning reads carry both SNVs | 10 nearly all carry both, few tell them apart.
One short reason under each panel; the row of nine ticks and crosses was removed (user comment 2026-12-19).
"""
import csv

from slidekit import S, page, write_page

R = {int(r["tree"]): r for r in csv.DictReader(open("hp_merged_5draws.tsv"), delimiter="\t")}
SOLVED, LEFT = [34, 60, 25, 4, 42, 39], [28, 24, 10]
assert sorted(SOLVED + LEFT) == sorted(R)
GREEN = "#3FA535"                                      # HP1-1 reads, as on read-pairs

W, H = 1200, 480
s = S("pair-rescue", W, H)


def half(x, y, r, sw=3):
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--c2)"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--c3)"/>')
    s.circle(x, y, r, None, "ink2", sw)


# ---- bottom: the three unsolved trees ----
PW, PG, Y0 = 384, 24, 0
WHY = {28: "沒有 read 跨到兩群", 24: "突變幾乎都一起出現", 10: "合法組合數量不足"}   # user comment 2026-12-19
for i, t in enumerate(LEFT):
    x0 = i * (PW + PG)
    s.rect(x0, Y0, PW, H - Y0, "panel", r=14)
    cy, r = Y0 + 70, 24
    small = min(int(R[t]["snv_a"]), int(R[t]["snv_b"])) < 40
    for dx, c, k in ((40, "c1", r), (108, "c2", r), (176, "c3", 14 if small else r)):
        s.circle(x0 + dx, cy, k, c, "on", 2)
    s.text(x0 + 108, cy + 56, f'{float(R[t]["ccf_a"]):.2f}', "h", "middle", "c2")
    s.text(x0 + 176, cy + 56, f'{float(R[t]["ccf_b"]):.2f}', "h", "middle", "c3d")
    s.arrow(x0 + 212, cy, x0 + 244, cy, None, "ink2", 4, head=12)
    s.circle(x0 + 280, cy, r, "c1", "on", 2); half(x0 + 346, cy, r)
    # reads over one SNV of each clone
    a, b = x0 + 118, x0 + 266
    ry = Y0 + 182
    for sx, c in ((a, "c2"), (b, "c3")):
        s.star(sx, ry, 16, "mut"); s.circle(sx + 30, ry, 10, c, "on", 1.5)

    def read(x1, x2, y, sites):
        s.raw(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" stroke="{GREEN}" stroke-width="5" stroke-linecap="round"/>')
        for sx, on in sites:
            s.circle(sx, y, 9, "mut") if on else s.circle(sx, y, 8, "on", "mut", 3)
    for j in range(5):
        y = ry + 44 + j * 34
        if t == 28:                                    # no read reaches both SNVs
            read(a - 62 + (j * 11) % 26, a + 52 - (j * 7) % 20, y, [(a, True)])
            read(b - 52 + (j * 7) % 20, b + 62 - (j * 11) % 26, y, [(b, True)])
        else:
            tell = t == 10 and j == 4
            read(x0 + 44 + (j * 23) % 34, x0 + PW - 44 - (j * 17) % 34, y, [(a, True), (b, not tell)])
    s.text(x0 + PW / 2, H - 56, WHY[t], "big", "middle", "mut")
    if t == 10:                                        # user 2026-12-19: 再具體一點; 5 runs: 95 spanning reads, 5 are "10" (76 "11", 14 "00")
        s.text(x0 + PW / 2, H - 20, "read 只有一條「10」", "b", "middle", "ink2")
    if t == 24:                                        # user comment 2026-12-19: 中間案例下面寫參考第八頁第一分類
        s.text(x0 + PW / 2, H - 20, "參考第 14 頁第一分類：同一 clone", "b", "middle", "ink2")

TITLE = "讀數配對：9 棵救回 6 棵，剩 3 棵分不開"
NOTES = (
    "這 50 棵樹裡，只用 HP 分群有 9 棵分不開，至少錯 3 次。這頁把 HP 和讀數配對放進同一個分群模型再分一次。沒有讀錯，read 模擬 5 次，至少 3 次群數對就算救回。"
    "圖上一個圓就是一群，這頁只看群數對不對，沒有看演化樹的形狀。9 棵救回 6 棵，"
    "圖上是沒救回的 3 棵，每格左邊是真正的三群，右邊是分群結果，紫色和黃色兩群的 CCF 很接近。read 是示意。"
    "左邊 0.57 和 0.49，小的那群只有 16 個 SNV，沒有任何一條 read 同時跨到兩群。"
    "中間 0.94 和 0.92，跨到的 read 幾乎兩個突變都帶，看起來就像第 14 頁第一分類的同一 clone。"
    "右邊 0.89 和 0.82，不是沒有合適的組合，第 14 頁說祖先到後代可以出現 10，這裡也有，只是太少：5 次模擬平均有 19 條 read 跨到兩群，只有 1 條是 10，有兩次一條都沒有，所以 5 次只對 2 次。"
)
# title typed by the user online (2026-12-19), kept as is, line break included
USER_TITLE = "讀數配對：9 棵救回 6 棵，有效解決小clone問題，和一半ccf相近的案例<br>剩 3 棵分不開"
html = page("pair-rescue", TITLE, s, notes=NOTES)
import slidekit
old = ">" + slidekit.FEATURE_TITLE["pair-rescue"] + "</h2>"
assert html.count(old) == 1
write_page("pair-rescue", html.replace(old, ">" + USER_TITLE + "</h2>"))
