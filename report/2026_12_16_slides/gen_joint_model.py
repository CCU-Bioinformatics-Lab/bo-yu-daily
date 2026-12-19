"""12-16 deck page joint-model (user 2026-12-19: 「第五頁插入新分群模型hp和read-pair聯合架構，也是用示意圖表示，一樣用第四頁中的haplcone模組來修改」).
The haploclone module of flow-features with the clustering step opened up: HP counts and read pairs enter ONE score; from 1 cluster, try one more cluster
and keep it only when the data get clearly more likely (autoexp/20261218/real11/m6c.py: mixture model + EM, likelihood ratio against simulated data).
Tree step drawn dashed: not evaluated yet for this model. Everything is 示意.
"""
from slidekit import S, page, write_page, docfile, lib

W, H = 1200, 540
s = S("joint-model", W, H)
ARW = dict(c="ink2", sw=4, head=14)
GREEN = "#3FA535"
YA, YB = 158, 372


def half(x, y, r, sw=2.5):
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--c2)"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--c3)"/>')
    s.circle(x, y, r, None, "ink2", sw)


def tick(x, y, ok):
    if ok:
        s.path(f"M{x - 11},{y} L{x - 3},{y + 9} L{x + 13},{y - 11}", "stok", 5.5)
    else:
        s.xmark(x, y, 10, "mut", 5.5)


def read(x1, x2, y, sites):
    s.raw(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" stroke="{GREEN}" stroke-width="4.5" stroke-linecap="round"/>')
    for x, on in sites:
        s.circle(x, y, 7.5, "mut") if on else s.circle(x, y, 7, "on", "mut", 2.5)


# ---- input files, as on flow-features ----
FX, FW, FH = 8, 124, 112
for y, lab in ((YA, "HP 分相"), (YB, "讀數配對")):
    docfile(s, FX, y - FH / 2, w=FW, h=FH)
    s.text(FX + FW / 2, y + FH / 2 + 30, lab, "b", "middle", "ink")
for i, (dx, w, c) in enumerate([(0, 40, "hp1"), (50, 46, "hp2"), (12, 54, "hp1"), (74, 26, "hp2"), (0, 30, "hp2"), (40, 52, "hp1")]):
    s.bar(FX + 12 + dx, YA - 28 + (i // 2) * 22, w, c, 10)
s.text(FX + 36, YA + 46, "HP1", "s", "middle", "hp1"); s.text(FX + 86, YA + 46, "HP2", "s", "middle", "hp2")
for j, (p, q) in enumerate(((1, 1), (1, 0), (0, 1))):
    read(FX + 14, FX + FW - 14, YB - 24 + j * 26, [(FX + 40, p), (FX + 84, q)])

# ---- module ----
BX, BY, BW, BH = 178, 52, 826, 476
s.rect(BX, BY, BW, BH, "panel", "ink2", r=18, sw=3)
s.text(BX + BW / 2, BY - 16, "HP＋read-pair 聯合分群", "h", "middle", "ink")
for y in (YA, YB):
    s.arrow(FX + FW + 8, y, BX - 6, y, **ARW)

# evidence 1: CCF of the SNVs; evidence 2: do two SNVs share reads
EX, EW = BX + 22, 218
for y, lab in ((YA, "比例像不像"), (YB, "有沒有一起出現")):
    s.rect(EX, y - 66, EW, 132, "on", "line2", r=12, sw=2)
    s.text(EX + EW / 2, y + 96, lab, "b", "middle", "ink")
ax = YA + 34
s.line(EX + 18, ax, EX + EW - 18, ax, "ink2", 2.5)
for cx, n in ((EX + 52, 3), (EX + 76, 4), (EX + 100, 3), (EX + 186, 5)):      # two humps: close clones look like one
    for k in range(n):
        s.circle(cx, ax - 12 - k * 15, 6, "unphased", None)
for x, c in ((EX + 66, "c3"), (EX + 152, "c2")):
    s.star(x, YB - 42, 11, "mut"); s.circle(x + 21, YB - 42, 7, c, None)
read(EX + 26, EX + EW - 26, YB - 8, [(EX + 66, 1), (EX + 152, 0)])
read(EX + 26, EX + EW - 26, YB + 20, [(EX + 66, 0), (EX + 152, 1)])
read(EX + 26, EX + EW - 26, YB + 48, [(EX + 66, 1), (EX + 152, 0)])

# one score
PX, PY = BX + 320, (YA + YB) / 2
for y in (YA, YB):
    s.line(EX + EW + 6, y, PX, y, "ink2", 4)
s.arrow(PX, YA, PX, PY - 40, **ARW); s.arrow(PX, YB, PX, PY + 40, **ARW)
s.circle(PX, PY, 34, "on", "hp1", 4)
s.line(PX - 15, PY, PX + 15, PY, "hp1", 7); s.line(PX, PY - 15, PX, PY + 15, "hp1", 7)
s.text(PX, YB + 34, "一起算", "b", "middle", "hp1")

# one more cluster?
CW, CH, CG = 90, 150, 24
X0 = PX + 66
s.arrow(PX + 38, PY, X0 - 4, PY, None, "ink2", 4, head=12)
s.text(X0 + 2 * CW + 1.5 * CG, YA - 34, "多切一群，更合理才切", "h", "middle", "ink")
for k in range(4):
    x = X0 + k * (CW + CG); cx = x + CW / 2
    best, bad = k == 2, k == 3
    s.rect(x, PY - CH / 2, CW, CH, "on", "stok" if best else "line2", r=12, sw=5 if best else 2, dash=bad)
    if k == 0:
        s.circle(cx, PY, 22, "unphased", None)
    elif k == 1:
        s.circle(cx, PY - 30, 18, "c1", None); half(cx, PY + 26, 19)
    else:
        for (dx, dy, c) in ((0, -40, "c1"), (0, 2, "c2"), (0, 44, "c3")):
            if not (bad and c == "c3"):
                s.circle(cx + dx, PY + dy, 16, c, None)
        if bad:
            s.circle(cx - 18, PY + 44, 13, "c3", None); s.circle(cx + 18, PY + 44, 13, "c3", None, op=.45)
    s.text(cx, PY + CH / 2 + 32, f"{k + 1} 群", "b", "middle", "stok" if best else "ink2")
    if k:
        gx = x - CG / 2
        s.arrow(gx - 10, PY, gx + 11, PY, None, "ink2", 3.5, head=9)
        tick(cx, PY - CH / 2 - 24, not bad)

# ---- next step: tree (not evaluated with this model) ----
TX, TW = 1042, 150
mid = X0 + 2 * (CW + CG) + CW / 2
s.path(f"M{mid} {PY + CH / 2 + 44} L{mid} {YB + 92} L{TX + TW / 2} {YB + 92}", c="stok", sw=4)
s.arrow(TX + TW / 2, YB + 92, TX + TW / 2, PY + 72, c="stok", sw=4, head=14)
s.rect(TX, PY - 66, TW, 132, "on", "ink2", r=14, sw=2.5, dash=True)
P = [(TX + 24, PY), (TX + 72, PY), (TX + 122, PY - 34), (TX + 122, PY + 34)]
for a, b in ((0, 1), (1, 2), (1, 3)):
    s.line(*P[a], *P[b], "line2", 3.5)
for q, c in zip(P, ("normal", "c1", "c2", "c3")):
    s.circle(*q, 14, c, "cellline" if c == "normal" else "on", 2)
s.text(TX + TW / 2, PY - 84, "排樹", "h", "middle", "ink2")

TITLE = "這星期：HP 和讀數配對一起分群"
NOTES = ("這頁說明上一頁的聯合分群怎麼做：把第 4 頁 haploclone 的分群那一步換掉，圖是示意。"
         "左邊兩種資料都進到分群。HP 分相看每個 SNV 的比例像不像同一群；讀數配對看兩個突變在同一條 read 上有沒有一起出現，從來不一起出現，就是不同群。"
         "重點是中間的加號：兩種證據放進同一個分數一起算，不是先用一個分完、再用另一個修。"
         "右邊決定幾群：從一群開始，每次試著多切一群，資料明顯更合理才切；不夠明顯就停，圖上停在三群。"
         "分好群才排樹。虛線框表示這星期只評估分群，還沒有看排樹的結果；這個模型目前是實驗程式，還沒放進 haploclone。")

write_page("joint-model", page("joint-model", TITLE, s, notes=NOTES))
