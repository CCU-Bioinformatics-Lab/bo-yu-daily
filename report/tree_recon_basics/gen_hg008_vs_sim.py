"""Page 17 (hg008-vs-sim): HG008 1+1-region tree with HP per branch (left) vs one fixed-parameter simulated truth tree (right).

Left (data, measured 2026-11-23):
  /bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv (ONT 54x, ClairS PASS, ASCAT 1+1 only) joined with labels.tsv `layer`.
  snv_hp HP1 / HP2 / NA (read without HP tag = 'unknown', grey).
    truncal 3,845: HP1 1,746, HP2 1,676, NA 423
    L111     136:  HP1 37,  HP2 78,  NA 21   (chr11 holds 51 of them, 48 on HP2; without chr11 34 vs 30)
    L48        5:  HP1 2,   HP2 3
    L16        2:  HP1 1,   HP2 1
  Not drawn: other_clade 182 (lost in one of 8 lines; 146 on chrX, mostly HP2), none 1,646 (not in the 8-line list).
  CCF = share of the 119 p23 single cells carrying the layer (lab_report/hg008_tree/2026-11-07_hg008_sc_check/): 119, 111, 48, 16.
  main clone share = 3,845 / (3,845 + 136 + 5 + 2) = 96.4%.
Right (simulated truth): pure_tumor_baseline seed 1 truth_tree.tsv / truth.tsv (linear tree; user 2026-11-23 asked to switch
  from the page-12 branching seed 6 to a linear tree; seed 1 chosen as clone 2 CCF closest to HG008 0.93)
  clone 4->clone 1 CCF 1.0 500 (A 231, B 269); clone 5->clone 2 CCF 0.95 91 (44/47); clone 1->clone 3 CCF 0.17 409 (197/212). A = HP1, B = HP2.
"""
from slidekit import S, page, write_page, tag
import lib

W, H = 1200, 540
PW = 588
s = S("hg008-vs-sim", W, H)
s.raw('<defs><pattern id="hatch" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
      '<rect width="8" height="8" fill="#FFFFFF"/><line x1="0" y1="0" x2="0" y2="8" stroke="#9AA3AE" stroke-width="3"/>'
      '</pattern></defs>')

BAR_W = 200


def legend(x, y, sim):
    items = [("hp1", "HP1"), ("hp2", "HP2")]
    for col, lab in items:
        s.rect(x, y - 14, 18, 18, col, r=2)
        s.text(x + 24, y, lab, "s", "start", col)
        x += 24 + lib.width(lab, 18) + 22
    if sim:
        s.raw(f'<rect x="{x}" y="{y - 14}" width="18" height="18" rx="2" style="fill:url(#hatch);stroke:#9AA3AE;stroke-width:1.5"/>')
        s.text(x + 24, y, "HP 未知：模擬沒有", "s", "start", "ink2")
    else:
        s.rect(x, y - 14, 18, 18, "unphased", r=2)
        s.text(x + 24, y, "HP 未知（read 沒有 HP 標記）", "s", "start", "ink2")


def block(nx, ny, col, label, cells, n, segs, note=None):
    """Right of a clone node: name + CCF, then the SNVs gained on the edge into it, split by HP."""
    x0 = nx + 32
    s.text(x0, ny + 2, label, "t", "start", col)
    if cells:
        s.text(x0 + lib.width(label, 20) + 10, ny + 2, cells, "s", "start", "ink2")
    y = ny + 30
    s.star(x0 + 8, y - 6, 9)
    s.text(x0 + 24, y, f"{n:,} 個 SNV", "s", "start", "mut")
    bx = x0 + 140
    tot = sum(c for c, _ in segs)
    xx = bx
    for c, k in segs:
        w = BAR_W * c / tot
        s.rect(xx, y - 16, w, 18, k, r=0)
        xx += w
    # numbers under the bar, each in its segment colour
    xx = bx
    parts = [(f"{c:,}", k if k != "unphased" else "ink2") for c, k in segs]
    for j, (t, k) in enumerate(parts):
        if j:
            s.text(xx, y + 24, "｜", "s", "start", "line2")
            xx += lib.width("｜", 18)
        s.text(xx, y + 24, t, "s", "start", k)
        xx += lib.width(t, 18) + 2
    if note:
        s.text(xx + 10, y + 24, note, "s", "start", "ink2")


def share_row(x, y, pct, frac):
    s.text(x, y, "main clone 占比", "s", "start", "ink")
    bx = x + 150
    s.rect(bx, y - 17, 170, 22, "on", "line2", r=0, sw=1.5)
    s.rect(bx, y - 17, 170 * pct / 100, 22, "mut", r=0)
    s.text(bx + 180, y, f"{pct:.1f}%", "t", "start", "mut")
    s.text(bx + 180 + lib.width(f"{pct:.1f}%", 20) + 8, y, frac, "s", "start", "ink2")


# ---- left: HG008 -----------------------------------------------------------------------------------------
s.rect(0, 0, PW, H, "panel", r=12)
s.text(24, 38, "HG008：8 株都是 copy number 1+1", "h", "start", "ink")
tag(s, PW - 120, 32, "資料實測", "real")
legend(24, 72, sim=False)

NX = 46
ys = [104, 156, 238, 320, 402]
for a, b in zip(ys, ys[1:]):
    s.line(NX, a, NX, b, "line2", 4)
s.circle(NX, ys[0], 12, "normal", "cellline", 1.5)
s.text(NX + 22, ys[0] + 6, "正常細胞", "s", "start", "ink2")
left = [  # user 2026-11-24: strict 1+1 set (lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/hg008_strict.tsv)
    ("c1", "clone 1  CCF 1.0", "119／119 顆單細胞帶", 3302, [(1446, "hp1"), (1503, "hp2"), (353, "unphased")], None),
    ("c2", "clone 2  CCF 0.93", "111／119 顆單細胞帶", 72, [(28, "hp1"), (30, "hp2"), (14, "unphased")], None),
    ("c6", "clone 3  CCF 0.40", "48／119 顆單細胞帶", 5, [(2, "hp1"), (3, "hp2")], None),
    ("c5", "clone 4  CCF 0.13", "16／119 顆單細胞帶", 2, [(1, "hp1"), (1, "hp2")], None),
]
for ny, (col, lab, cells, n, segs, note) in zip(ys[1:], left):
    s.circle(NX, ny, 18, col, "cellline", 1.5)
    block(NX, ny - 16, col, lab, cells, n, segs, note)
share_row(24, 488, 97.7, "3,302／3,381 個")
s.text(24, 524, "只用 8 株都是 1+1、在參考樹主線上的 SNV", "s", "start", "mute")

# ---- right: diplosim with HG008 parameters, the tree picked from 10,000 seeds (user 2026-11-24) -----------
# lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/ plan C: --n-clones 4 --n-snv 4000 --prop-truncal-snvs 0.98
# --coverage 56, purity 1, seeds 1-10,000; rule (fixed before running): linear + SNVs decreasing + CCF within
# +-0.10 of HG008 -> 22 trees; closest = seed 5825. HP per edge from select/seed5825/truth/snv_edges.tsv (A = HP1).
RX = PW + 24
s.rect(RX, 0, PW, H, "panel", r=12)
s.text(RX + 24, 38, "diplosim：照 HG008 設定，挑出的一棵", "h", "start", "ink")
tag(s, RX + PW - 140, 32, "模擬真值樹", "real")
legend(RX + 24, 72, sim=True)

cs = [(RX + NX, y) for y in ys]
for a, b in zip(cs, cs[1:]):
    s.line(*a, *b, "line2", 4)
s.circle(*cs[0], 12, "normal", "cellline", 1.5)
s.text(cs[0][0] + 22, cs[0][1] + 6, "正常細胞", "s", "start", "ink2")
right = [
    (cs[1], "c1", "clone 1  CCF 1.0", 3920, [(1972, "hp1"), (1948, "hp2")]),
    (cs[2], "c2", "clone 2  CCF 0.93", 71, [(32, "hp1"), (39, "hp2")]),
    (cs[3], "c6", "clone 3  CCF 0.41", 5, [(2, "hp1"), (3, "hp2")]),
    (cs[4], "c5", "clone 4  CCF 0.21", 4, [(1, "hp1"), (3, "hp2")]),
]
for (nx, ny), col, lab, n, segs in right:
    s.circle(nx, ny, 18, col, "cellline", 1.5)
    block(nx, ny - 16, col, lab, None, n, segs)
share_row(RX + 24, 488, 98.0, "3,920／4,000 個")
s.text(RX + 24, 524, "10,000 棵中挑出最像的 1 棵（seed 5825）", "s", "start", "mute")

TITLE = "從 10,000 棵挑出的模擬樹：每群 SNV 數、CCF、HP 都接近 HG008"
NOTES = ("這頁要看的是：diplosim 照 HG008 設定模擬很多次，挑出最像 HG008 的一棵，放在一起比；下一頁會看到同樣設定其實會長出很多種樹。"
         "左邊是 HG008，只用 8 株都是 copy number 1 加 1、在參考樹主線上的 3,381 個 SNV，和模擬一樣只有 SNV、沒有 copy number 變化；CCF 是帶這一層的單細胞比例。"
         "右邊是 diplosim：照 HG008 設定 4 群、4,000 個 SNV、main clone 98%，跑了 10,000 次，用跑之前定好的規則挑：直線、每群 SNV 數由上往下遞減、CCF 都在 HG008 的正負 0.1 以內，只有 22 棵符合，這是最像的 seed 5825。"
         "比起來：main clone 都是九成七、九成八；clone 2 是 72 對 71 個；clone 3 都是 5 個；clone 4 是 2 對 4 個；CCF 是 0.93、0.40、0.13 對 0.93、0.41、0.21。每一層的 HP 也大致各半。"
         "要提醒的是，這一棵是挑出來的，10,000 棵裡只有 0.22% 長這樣，像不代表模擬器自然會產生 HG008 這種樹。")

write_page("hg008-vs-sim", page("hg008-vs-sim", TITLE, s, notes=NOTES))
