"""12-16 deck page hp-cluster: how PyClone clusters (left, baseline) vs how haploclone clusters with HP (right).
Pure picture (user 2026-12-15: 「插入新一頁全圖案說明 hp 是怎麼分群，之前 pyclone 是怎麼分群的，左邊 pyclone 右邊我的分群軟體」).

Top of each panel (示意): reads at one SNV with CCF 0.5. Left: all 16 reads together (both parents, grey), 4 alt,
value = 4 / 16 ≈ CCF ÷ 2. Right: the same reads split by germline phasing; the SNV is on HP1, so 8 HP1 reads
give 4 / 8 ≈ CCF; the 8 HP2 reads are always ref and are dropped (greyed, crossed out).
Bottom of each panel (實際結果): per-SNV values from a real diplosim tree, same 60 SNVs (20 per true clone) in both
panels, coloured by true clone; left = 2 × alt / (ref + alt), right = alt / (alt + ref) on the SNV's own HP.

Source data: /bip8_disk/boyu114/feature_eval_20261212_data/pairs/s17/in/{data_hp.tsv, truth.tsv, truth_tree.tsv}
(diplosim, 3 clones, 1000 SNV, purity 1.0, 40x, 1+1; same trees as lab_report/haploclone_reconstruction/
2026-12-12c_feature_eval_hp/ and 2026-12-15_pairs_only/). Seed 17 chosen from the 50 trees: subclone CCFs 0.75 / 0.39
(differ 0.36), all 1000 SNVs: per-clone SD left (2×VAF) 0.164 / 0.156 / 0.132, right (own-HP VAF) 0.000 / 0.101 / 0.114;
nearest-true-CCF assignment wrong 21% (left) vs 4% (right). Seed choice scan: scratch scan.py (not kept).
"""
import csv
import random
import statistics as st

from slidekit import S, page, write_page, tag

SEED = 17
D = f"/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s{SEED}/in/"


def fmt(v):
    return "1.0" if v >= 0.995 else f"{v:.2f}"


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


tree = rd(D + "truth_tree.tsv")
truth = {r["mutation_id"]: r["clone"] for r in rd(D + "truth.tsv")}
CCF = {t["clone"]: float(t["true_ccf"]) for t in tree}
ORDERED = sorted(CCF, key=lambda c: -CCF[c])          # trunk first
COL = dict(zip(ORDERED, ["c1", "c2", "c3"]))          # deck convention: main green, subclones purple / yellow

vals = {c: [] for c in CCF}
for r in rd(D + "data_hp.tsv"):
    h = r["snv_hp"]
    if h not in ("HP1", "HP2"):
        continue
    rc, ac = int(r["ref_counts"]), int(r["alt_counts"])
    k = h[-1]
    a, rr = int(r["alt_hp" + k]), int(r["ref_hp" + k])
    if rc + ac == 0 or a + rr == 0:
        continue
    vals[truth[r["mutation_id"]]].append((2 * ac / (rc + ac), a / (a + rr)))

SD = {c: (st.pstdev(v[0] for v in vals[c]), st.pstdev(v[1] for v in vals[c])) for c in CCF}
rng = random.Random(1)
PTS = [(c, *v, rng.uniform(0, 1)) for c in ORDERED for v in rng.sample(vals[c], 20)]
print("seed", SEED, "CCF", {c: round(CCF[c], 2) for c in ORDERED})
print("SD all SNVs (left 2xVAF, right own-HP VAF):", {round(CCF[c], 2): tuple(round(x, 3) for x in SD[c]) for c in ORDERED})
print("left max in sample", max(p[1] for p in PTS))

W, H = 1200, 640
PW = 585
s = S("hp-cluster", W, H)


def site(x, y, on, r=5):
    if on:
        s.circle(x, y, r + 1, "mut")
    else:
        s.circle(x, y, r, "on", "mut", 2)


ALT_L = {1, 5, 9, 12}   # 4 alt reads out of 16, mixed parents
ALT_R = {0, 1, 2, 3}    # the same 4 alt reads, all on HP1, grouped on top so one label fits (user comment 2026-12-19)
HP11 = "#3FA535"          # HP1-1 reads: green, different from the main-clone green


def reads_left(x0):
    a, b, sx = x0 + 40, x0 + 330, x0 + 185
    s.star(sx, 82, 13, "mut")
    for j in range(16):
        y = 104 + j * 14
        s.line(a + (j * 37) % 50, y, b - (j * 23) % 50, y, "ink2", 3)
        site(sx, y, j in ALT_L)
    s.line(sx, 96, sx, 322, "line2", 1.5, dash=True)
    fx = x0 + 460
    s.text(fx, 200, "VAF = 4／16", "b", "middle", "ink")   # user comment 2026-12-15: 改成是 vaf*2 變成 ccf 的算法
    s.text(fx, 236, "CCF ≈ VAF × 2", "b", "middle", "mut")


def reads_right(x0):
    a, b, sx = x0 + 70, x0 + 330, x0 + 200
    s.text(x0 + 56, 89, "HP1", "b", "end", "hp1")
    s.bar(a, 82, b - a, "hp1", 14)
    s.star(sx, 82, 13, "mut")
    for j in range(8):
        y = 104 + j * 13
        if j in ALT_R:
            s.raw(f'<line x1="{a + (j * 37) % 40}" y1="{y}" x2="{b - (j * 23) % 40}" y2="{y}" stroke="{HP11}" stroke-width="4" stroke-linecap="round"/>')
        else:
            s.line(a + (j * 37) % 40, y, b - (j * 23) % 40, y, "hp1", 3)
        site(sx, y, j in ALT_R)
    s.raw(f'<text x="{b + 12}" y="131" text-anchor="start" class="b" style="fill:{HP11}">HP1-1</text>')
    s.text(b + 12, 183, "HP1", "b", "start", "hp1")
    s.text(x0 + 56, 222, "HP2", "b", "end", "hp2")
    s.bar(a, 215, b - a, "hp2", 14)
    for j in range(8):
        y = 236 + j * 12
        s.line(a + (j * 29) % 40, y, b - (j * 31) % 40, y, "hp2", 3, op=.3)
        s.circle(sx, y, 4.5, "on", "line2", 1.5)
    s.xmark(x0 + 360, 278, 16, "mut", 5)
    fx = x0 + 470
    s.text(fx, 146, "VAF = 4／8", "b", "middle", "ink")
    s.text(fx, 182, "CCF ≈ VAF", "b", "middle", "mut")


AX0, AX1, XMAX = 50, 545, 1.4
SY0, SY1 = 386, 462   # jitter band


def strip(x0, idx):
    def X(v):
        return x0 + AX0 + (AX1 - AX0) * min(v, XMAX) / XMAX
    s.line(X(0), SY1 + 12, X(XMAX), SY1 + 12, "ink2", 2)
    for t in (0, 0.5, 1.0):
        s.line(X(t), SY1 + 12, X(t), SY1 + 20, "ink2", 2)
        s.text(X(t), SY1 + 44, f"{t:.1f}" if t else "0", "n", "middle", "ink2")
    s.text(X(XMAX), SY1 + 44, "CCF", "b", "end", "ink2")
    for c in ORDERED:                                  # true CCF: triangle + number above the band
        x = X(CCF[c])
        s.poly([(x - 9, SY0 - 22), (x + 9, SY0 - 22), (x, SY0 - 8)], COL[c])
        s.text(x, SY0 - 30, fmt(CCF[c]), "n", "middle", COL[c])
    for c, l, r, j in PTS:
        v = (l, r)[idx]
        s.circle(X(v), SY0 + 4 + j * (SY1 - SY0 - 8), 6, COL[c], "on", 1.2, op=.9)


for k, (x0, name) in enumerate([(0, "PyClone-VI（總讀數）"), (615, "haploclone（HP 分群）")]):
    s.rect(x0, 0, PW, SY1 + 128, "panel", r=14)
    s.text(x0 + PW / 2, 46, name, "big", "middle", "ink")
    s.line(x0 + 20, 338, x0 + PW - 20, 338, "line", 2)
    strip(x0, k)
    # clone count right on the 50 trees (user 2026-12-15: 「第五頁多加兩方比較數字，比較群數對就好」; summary_pyclone.txt)
    s.line(x0 + 20, SY1 + 64, x0 + PW - 20, SY1 + 64, "line", 1.2)
    s.text(x0 + PW / 2, SY1 + 106, ("群數對：27 棵（共 50）", "群數對：41 棵（共 50）")[k], "big", "middle", ("ink2", "hp1")[k])
reads_left(0)
reads_right(615)
s.line(600, 20, 600, SY1 + 110, "ink", 3)

# alt / ref legend + 示意 / 實際結果 pills
tag(s, 445, 300, "示意", "demo")
tag(s, 1060, 300, "示意", "demo")
lx = 470
site(lx - 40, 92, True); s.text(lx - 28, 99, "alt", "s", "start", "ink")
site(lx + 30, 92, False); s.text(lx + 42, 99, "ref", "s", "start", "ink")

cc = "／".join(fmt(CCF[c]) for c in ORDERED)
s.text(W / 2, H - 10, f"點圖：第 {SEED} 棵樹（CCF {cc}），每列 60 個 SNV；群數對：同參數 50 棵（3 個 clone、1000 個 SNV、purity 1.0、40×）",
       "s", "middle", "mute")

sdl = "／".join(f"{SD[c][0]:.2f}" for c in ORDERED)
sdr = "／".join(f"{SD[c][1]:.2f}" for c in ORDERED)
TITLE = "HP 分相：怎麼分群"
NOTES = ("左邊是 PyClone-VI 的做法（PhyClone 建議用它先分群）：在每個 SNV 位置，把兩條親代染色體的 read 全部放在一起算，"
         "上面例子 16 條 read 裡 4 條帶突變，4 除以 16，大約是 CCF 的一半；每個 SNV 都算出這個值，再照這個值分群。"
         "右邊是 haploclone：先用 germline 分相把 read 分成 HP1 和 HP2，這個 SNV 在 HP1 上，"
         "就只用 HP1 的 read。帶突變的 4 條是 HP1-1，畫成綠色；沒帶突變的 4 條是 HP1，維持藍色。HP1-1 除以 HP1-1 加 HP1，4 除以 8，大約就是 CCF；"
         "HP2 那邊永遠是 ref，不帶資訊，所以丟掉。接著對這個值做二項式混合模型分群，用 bootstrap 檢定決定幾群，"
         "分好的群在建樹時固定不動。"
         "最下面是同一批 50 棵樹（第 19 頁那 50 棵）分群後群數對的棵數：左邊實際跑 PyClone-VI（總讀數，預設 beta-binomial）27 棵，"
         "右邊 haploclone 的 HP 預先分群 41 棵；PyClone-VI 改用 binomial 是 38 棵，讓它吃同 HP 讀數是 38 到 39 棵，"
         "所以差別來自 HP 資訊，不是分群程式。"
         f"下排是第 {SEED} 棵模擬樹的實際數字，三個 clone 的 CCF 是 {cc}，每群畫 20 個 SNV，顏色是真正屬於哪個 clone。"
         f"用全部 1000 個 SNV 算，每群的標準差左邊是 {sdl}，右邊是 {sdr}，右邊三群比較分得開。"
         "40× 下總讀數大約 40 條、CCF 要乘 2；同 HP 只有大約 20 條，但直接就是 CCF。"
         "50 棵樹上，加 HP 預先分群讓整棵樹全對從 4 棵變成 18 棵。"
         "注意：CCF 約等於 VAF 乘 2（同 HP 時約等於 VAF）只在 1+1、purity 1 的區域成立。一般情況要依拷貝數和 purity 換算："
         "總讀數 VAF 等於 purity 乘 CCF 乘帶突變的拷貝數，除以 purity 乘總拷貝數加上 1 減 purity 乘 2；"
         "同 HP 時分母換成 purity 乘這條 HP 的拷貝數加上 1 減 purity。拷貝數增加時，帶突變的拷貝數要猜；"
         "HP 的好處是每條 HP 有幾份是已知的，只要在那一條上猜，這部分在後面拷貝數區域的兩頁處理。")  # user 2026-12-15: 補在講稿

write_page("hp-cluster", page("hp-cluster", TITLE, s, notes=NOTES))
