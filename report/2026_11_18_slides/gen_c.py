"""Section C pages of the 2026-11-18 deck (user 11-16: 為什麼難重建 + 方案):
sim-why  (merged old sim-shape + sim-why): the data cannot tell close clones apart
sim-stuck: the search stops changing the clone count after burn-in
decide   : what the meeting should decide (M1)

Sources (BRIEF 11-16 row): lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat (README §5 clones cut 2.7/3.1, exact tree
3/20 and 1/20 at 400x; per_clone_c01-c10.tsv), lab_report/haploclone_reconstruction/2026-11-15_close_ccf_oracle (§3 ceiling by gap),
haploclone logs and traces /bip8_disk/boyu114/diplosim_ofat_2026-11-14/c01_center/work/ (60x center).
"""
import csv
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from slidekit import S, page, write_page, tag  # noqa: E402
from lib import width  # noqa: E402
from gen_bg import mark  # noqa: E402
from gen_sim import BINS, bin_rate, per_clone, sep, edge, node  # noqa: E402

RUNS = Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c01_center/work")


def pill(s, x_right, y, text, kind):
    w = width(text, 18) + 24
    tag(s, x_right - w, y, text, kind)


# ---- sim-why: data cannot tell close clones apart --------------------------------------

def p_why():
    s = S("pwhy", 1200, 470)
    rows = per_clone()
    H = 432

    # ① close CCF -> VAF clouds overlap (computed; footnote kept by user 11-16)
    s.rect(0, 0, 390, H, "panel", None, r=10)
    s.text(14, 32, "① CCF 相近：VAF 重疊", "h")
    pill(s, 378, 32, "計算值", "demo")
    x0, x1, v0, v1 = 70, 372, 0.08, 0.34
    X = lambda v: x0 + (v - v0) / (v1 - v0) * (x1 - x0)
    s.circle(84, 70, 7, "c2", "cellline")
    s.text(96, 76, "0.49 群", "s", "start", "c2")
    s.circle(194, 70, 7, "c1", "cellline")
    s.text(206, 76, "0.42 群", "s", "start", "c1")
    for d, base in [(60, 170), (400, 270)]:
        va, vb, sd, _ = sep(d, False)
        s.line(x0, base, x1, base, "line2", 1.5)
        s.text(14, base - 8, f"{d}×", "b")
        for v, col in [(va, "c2"), (vb, "c1")]:
            pts = []
            for i in range(61):
                x = v0 + (v1 - v0) * i / 60
                pts.append((X(x), base - 70 * math.exp(-0.5 * ((x - v) / sd) ** 2) * (0.0202 / sd) ** 0.6))
            s.path("M" + " L".join(f"{p:.1f} {q:.1f}" for p, q in pts), col, 3)
    s.text(372, 296, "VAF", "s", "end")
    s.text(14, 350, "就算已知真值 CCF，差 < 0.1 的群", "s")
    s.text(14, 378, "60× 只找回 0–10%，400× 20–57%", "s")
    s.text(14, 414, "第 7 棵樹的兩群", "s", "start", "mute")

    # ② found share vs CCF gap, 400x vs 60x (from old sim-shape)
    x0 = 405
    s.rect(x0, 0, 390, H, "panel", None, r=10)
    s.text(x0 + 14, 32, "② 差距小、深度低就找不回", "h")
    ax0, ax1, top, h = x0 + 66, x0 + 374, 96, 200

    def yv(v):
        return top + h - v * h
    for g in (0, .5, 1):
        s.line(ax0, yv(g), ax1, yv(g), "line", 1.5)
        s.text(ax0 - 8, yv(g) + 6, f"{int(g * 100)}%", "n", "end", "mute")
    xs = [ax0 + 26 + i * (ax1 - ax0 - 52) / 3 for i in range(4)]
    for i, (lab, lo, hi) in enumerate(BINS):
        s.text(xs[i], top + h + 26, lab, "s", "middle")
    s.text((ax0 + ax1) / 2, top + h + 54, "和 CCF 最近的另一群差多少", "s", "middle", "ink2")
    for lab, cell, colr in (("400×", "c04_depth400", "ink"), ("60×", "c01_center", "stdis")):
        ps = [(xs[i], yv(bin_rate(rows, cell, lo, hi)[0])) for i, (_, lo, hi) in enumerate(BINS)]
        for p, q in zip(ps, ps[1:]):
            s.line(p[0], p[1], q[0], q[1], colr, 3)
        for x, y in ps:
            s.circle(x, y, 7, colr, "on", 2)
        if cell == "c01_center":
            s.text(ps[-1][0] + 20, ps[-1][1] + 40, lab, "b", "end", colr)
        else:
            s.text(ps[-1][0] - 4, ps[-1][1] - 16, lab, "b", "middle", colr)
    s.text(x0 + 14, 68, "縱軸：群被找回的比例", "s")
    s.text(x0 + 14, 386, "加和不加 HP 平均；每點 10 棵樹的", "s", "start", "mute")
    s.text(x0 + 14, 414, "非主幹群", "s", "start", "mute")

    # ③ clone count and tree shape are also wrong (actual), HP vs no HP
    x0 = 810
    s.rect(x0, 0, 390, H, "panel", None, r=10)
    s.text(x0 + 14, 32, "③ 群數、樹形也選不對", "h")
    pill(s, x0 + 376, 70, "實際結果", "real")
    s.text(x0 + 14, 70, "60× 切出幾群", "b")
    bx, unit = x0 + 120, 46
    for i, (lab, v, col) in enumerate([("真值", 5, None), ("不加 HP", 2.7, "ink2"), ("加 HP", 3.1, "hp1")]):
        y = 102 + i * 34
        s.text(bx - 10, y + 6, lab, "s", "end", col or "ink")
        if col:
            s.rect(bx, y - 10, v * unit, 20, col, None, r=4)
        else:
            s.rect(bx, y - 10, v * unit, 20, None, "ink", r=4, dash=True, sw=2)
        s.text(bx + v * unit + 8, y + 6, f"{v:g}", "s", "start", col or "ink")
    s.line(x0 + 14, 212, x0 + 376, 212, "line2", 1.5, dash=True)
    s.text(x0 + 14, 246, "400× 樹形完全對", "b")
    s.text(x0 + 14, 278, "不加 HP 3／20、加 HP 1／20", "s")
    # two arrangements that fit the same CCFs
    pill(s, x0 + 376, 314, "推論", "infer")
    r0, a, b = (x0 + 70, 326), (x0 + 46, 366), (x0 + 94, 366)
    edge(s, r0, a, 2.5)
    edge(s, r0, b, 2.5)
    node(s, *r0, "ink", 8)
    node(s, *a, "c2", 9)
    node(s, *b, "c1", 9)
    s.text(x0 + 70, 404, "兄弟", "s", "middle")
    l0, l1, l2 = (x0 + 170, 322), (x0 + 170, 350), (x0 + 170, 378)
    edge(s, l0, l1, 2.5)
    edge(s, l1, l2, 2.5)
    node(s, *l0, "ink", 8)
    node(s, *l1, "c2", 9)
    node(s, *l2, "c1", 9)
    s.text(x0 + 170, 404, "一條線", "s", "middle")
    s.text(x0 + 214, 356, "CCF 都說得通", "s")

    notes = ('這頁要看的是：只放 SNV、全部 1+1，這已經是最簡單的情況，資料本身就分不開 CCF 相近的群。'
             '左邊用第 7 棵樹的 0.49 和 0.42 兩群算：60× 時兩群的 VAF 幾乎疊在一起，400× 才稍微分開；就算已知真值 CCF，差不到 0.1 的群，60× 只找回一成以下。'
             '中間是實際重建：橫軸是這一群和 CCF 最近的另一群差多少，黑色 400×、棕色 60×。差越小、深度越低，越找不回來。'
             '右邊：60× 時真值有 5 群，不加 HP 只切出 2.7 群，加 HP 3.1 群，多一點但還差很多。'
             '就算到 400×，樹形完全對的也只有 20 次裡 3 次和 1 次。我們的推論是：兩群排成兄弟或一條線，CCF 都說得通，所以樹形也有多種解。')
    html = page("sim-why", "只有 SNV、全部 1+1，資料就分不開：CCF 相近、深度低時，群數和樹形都選不對", s, notes=notes)
    write_page("sim-why", html.replace("資料就分不開：", "資料就分不開：<br>", 1))


# ---- sim-stuck: the search stops changing the clone count after burn-in -----------------

def burnin_nodes(log):
    pts = {}
    for line in open(log):
        m = re.search(r"chain: (\d+) \|\| iter: (\d+),.*num_nodes: (\d+)", line)
        if m:
            c, i, n = map(int, m.groups())
            pts.setdefault(c, []).append((i, n))
    return pts


def trace_nodes(tsv):
    pts = {}
    for r in csv.DictReader(open(tsv), delimiter="\t"):
        c, i = int(r["chain"]), int(r["iter"])
        if i % 50 == 0:
            pts.setdefault(c, []).append((1000 + i, int(r["num_nodes"])))
    return pts


def stuck_stats():
    frozen, chains, visited = 0, 0, set()
    runs = sorted(RUNS.glob("run_s*_h?.log"))
    for log in runs:
        for c, pts in burnin_nodes(log).items():
            visited |= {n for i, n in pts if i > 0}
        tsv = log.with_suffix("") / "iterations.tsv"
        per = {}
        for r in csv.DictReader(open(tsv), delimiter="\t"):
            per.setdefault(r["chain"], set()).add(r["num_nodes"])
        frozen += sum(len(v) == 1 for v in per.values())
        chains += len(per)
    return frozen, chains, len(runs), min(visited), max(visited)


def p_stuck():
    s = S("pstuck", 1200, 470)
    H = 300
    # left: how MCMC searches (示意)
    s.rect(0, 0, 440, H, "panel", None, r=10)
    s.text(14, 32, "重建程式怎麼找樹", "h")
    pill(s, 428, 32, "示意", "demo")
    steps = [("1", "改一點", "拆群、併群、搬位置"), ("2", "算分數", "資料有多支持"), ("3", "好就留", "差的偶爾也留")]
    for k, (n, a, b) in enumerate(steps):
        y = 74 + k * 52
        s.circle(30, y, 14, "ink2")
        s.text(30, y + 6, n, "s", "middle", "on")
        s.text(54, y + 7, a, "b")
        s.text(150, y + 7, b, "s", "start", "ink2")
    s.path("M400 74 C430 74 430 178 400 178", "ink2", 2.5)
    s.poly([(392, 74), (402, 68), (402, 80)], "ink2")
    s.text(372, 132, "重複", "s", "middle")
    # timeline: burn-in then recorded
    y = 236
    s.rect(14, y - 14, 140, 28, "hl", "line2", r=6)
    s.text(84, y + 6, "暖身 1,000 步", "s", "middle")
    s.rect(160, y - 14, 266, 28, "on", "line2", r=6)
    s.text(293, y + 6, "記錄 3,000 步", "s", "middle")
    s.text(14, 284, "暖身結束時，留下分數最高的樹", "s")

    # right: actual trace, tree 7, no HP, seed 2 (E-1: same tree as the other simulation pages)
    x0 = 455
    s.rect(x0, 0, 745, H, "panel", None, r=10)
    s.text(x0 + 14, 32, "第 7 棵樹 60×：每一步切成幾群", "h")
    pill(s, 1188, 32, "實際結果", "real")
    log = RUNS / "run_s7_base_h2.log"
    bi = burnin_nodes(log)
    tr = trace_nodes(RUNS / "run_s7_base_h2" / "iterations.tsv")
    px0, px1, py0, py1 = x0 + 70, x0 + 720, 250, 70     # y for 1 and 6 clones
    X = lambda i: px0 + (px1 - px0) * i / 4000
    Y = lambda n: py0 + (py1 - py0) * (n - 1) / 5
    s.rect(px0, py1 - 6, X(1000) - px0, py0 - py1 + 12, "hl", None, r=0)
    s.text((px0 + X(1000)) / 2, py0 + 22, "暖身", "s", "middle")
    s.text((X(1000) + px1) / 2, py0 + 22, "記錄", "s", "middle")
    for n in range(1, 7):
        s.text(px0 - 10, Y(n) + 6, str(n), "n", "end", "mute")
        s.line(px0, Y(n), px1, Y(n), "line", 1)
    s.line(px0, Y(5), px1, Y(5), "ink", 2, dash=True)
    s.text(px1, Y(5) - 8, "真值 5 群", "s", "end")
    cols = ["hp1", "stdis", "c1", "c2"]
    for c in sorted(bi):
        pts = [(i, n) for i, n in bi[c] if i < 1000] + tr.get(c, [])
        d, prev = "", None
        for i, n in pts:
            x, yy = X(i), Y(n) + (c - 1.5) * 3
            d += (f"M{x:.1f} {yy:.1f}" if prev is None else f" L{x:.1f} {prev:.1f} L{x:.1f} {yy:.1f}")
            prev = yy
        d += f" L{px1:.1f} {prev:.1f}"
        s.path(d, cols[c], 2.5)
    s.text(x0 + 14, 294, "縱軸：切成幾群；4 條線＝同時跑的 4 條搜尋", "s", "start", "mute")

    # bottom: count over all 60x runs + the two readings
    frozen, chains, total, lo, hi = stuck_stats()
    s.rect(0, 318, 440, 150, "on", "line2", r=10, sw=1.5)
    s.text(16, 354, f"60× 的 {total} 次重建", "b")
    s.text(16, 390, f"暖身時試過 {lo}–{hi} 群", "s")
    s.text(16, 422, f"暖身後群數不再變：{frozen}／{chains} 條搜尋", "s")
    s.text(16, 452, "暖身時走過的 5 群樹，分數都較低", "s", "start", "ink2")
    for k, (ok_t, a, b) in enumerate([("資料只支持較少群", "換搜尋方法也沒用", "→ 合併真值群再比"),
                                     ("搜尋卡住", "改善搜尋就有用", "→ 多跑、加拆群步驟")]):
        x = 455 + k * 380
        s.rect(x, 318, 365, 150, "panel", None, r=10)
        s.text(x + 16, 354, f"解釋{'甲乙'[k]}：{ok_t}", "b")
        s.text(x + 16, 390, a, "s")
        s.text(x + 16, 422, b, "s", "start", "ink2")
    pill(s, 1200, 456, "推論", "infer")

    notes = ('這頁要看的是第二類問題：重建程式的搜尋，暖身之後就不再改群數。'
             '左邊是它怎麼找樹：每一步改一點，例如拆一群或併兩群，算資料有多支持，好的就留下，再重複。前 1,000 步是暖身，結束時留下分數最高的樹，後面 3,000 步才記錄。'
             '右邊是第 7 棵樹在 60× 的實際過程，4 條線是同時跑的 4 條搜尋。暖身時群數上下跳，最後都停在 3 群，記錄的 3,000 步完全不動，真值是 5 群。'
             f'左下：60× 的 {total} 次重建，暖身時試過 {lo} 到 {hi} 群，暖身後 {chains} 條搜尋裡有 {frozen} 條群數都不再變。暖身時走過的 5 群樹，分數都比最後選的低，但不一定是正確的 5 群。'
             '右下是兩種解釋，目前分不出來：一是資料只支持較少群，換搜尋方法也沒用；二是搜尋卡住，改善搜尋就有用。下一頁講怎麼分辨。')
    write_page("sim-stuck", page("sim-stuck", "搜尋暖身後群數就不再變：是卡住，還是資料只支持較少群，還分不出來", s, notes=notes))


# ---- decide: what the meeting should decide (M1) ---------------------------------------

def p_decide():
    s = S("pdecide", 1200, 500)
    # the question to decide
    s.rect(0, 0, 1200, 56, "hl", None, r=10)
    s.text(600, 36, "請老師決定：目標要不要從「完美重建 CCF 相近的群」，放寬成「只比資料分得開的群」？", "b", "middle")

    # first step: diagnosis (separate from the options)
    s.rect(0, 72, 1200, 112, "panel", None, r=10)
    s.text(16, 106, "先做：分辨是哪一種", "h")
    s.text(16, 140, "比較真值樹和重建樹的分數", "s")
    s.text(16, 168, "不必重跑搜尋，約半天", "s", "start", "ink2")
    for k, (a, b) in enumerate([("真值樹分數較高", "→ 搜尋卡住 → 方案乙"), ("真值樹分數較低", "→ 資料分不開 → 方案甲")]):
        x = 420 + k * 390
        s.rect(x, 88, 370, 80, "on", "line2", r=8, sw=1.5)
        s.text(x + 16, 122, a, "b")
        s.text(x + 16, 154, b, "s", "start", "ink2")

    # options
    cards = [
        (True, "方案甲：合併分不開的群再比", ["改：評分方式", "好：反映資料極限",
                                         "險：等於放寬目標", "驗：合併規則先定好，", "　　原始數字並列"], "傾向（若資料分不開）"),
        (True, "方案乙：改善搜尋", ["改：重建程式的搜尋", "好：卡住時可多找回群",
                               "險：資料分不開時沒用", "驗：多次搜尋結果一致、", "　　群數會移動"], "傾向（若搜尋卡住）"),
        (False, "排除：調整偏好，多切群", ["改：重建程式的偏好設定", "好：改動小",
                                     "險：資料不支持，", "　　會切出假的群", "驗：假群數量"], "不建議"),
    ]
    W, G, top = 388, 18, 200
    for k, (ok, head, lines, lean) in enumerate(cards):
        x = k * (W + G)
        s.rect(x, top, W, 230, "on" if ok else "panel", "line2", r=10, sw=1.5, dash=not ok)
        mark(s, x + 24, top + 30, ok, r=8)
        s.text(x + 44, top + 36, head, "b")
        for j, t in enumerate(lines):
            s.text(x + 20, top + 72 + j * 28, t, "s", "start", "ink2")
        s.text(x + 20, top + 214, lean, "s", "start", "c4" if ok else "mut")

    # limits
    s.text(0, 466, "限制：", "b")
    s.text(66, 466, "模擬樹的非主幹群有 42% 和最近一群 CCF 差 < 0.1，沒和真實腫瘤核對；只用一個 sample；", "s", "start", "ink2")
    s.text(66, 494, "有拷貝數變化的區域還沒模擬", "s", "start", "ink2")

    notes = ('這頁請老師決定一件事：目標要不要從完美重建 CCF 相近的群，放寬成只比資料分得開的群。'
             '在決定之前，先做中間這一步：比較真值樹和重建樹的分數，不必重跑搜尋，大約半天。真值樹分數較高，表示搜尋卡住，走方案乙；真值樹分數較低，表示資料分不開，走方案甲。'
             '方案甲是把資料分不開的群在真值裡先合併再比，好處是反映資料的極限，風險是等於放寬目標，所以合併規則要事先定好，原始數字也並列。'
             '方案乙是改善搜尋，卡住時能多找回群，但如果是資料分不開就沒有用。'
             '右邊灰色虛線是我們排除的做法：調整偏好讓它多切群，資料不支持，會切出假的群。'
             '最下面是限制：模擬樹裡四成多的群和最近一群差不到 0.1，這個比例沒和真實腫瘤核對；只用一個 sample；有拷貝數變化的區域還沒模擬。')
    write_page("decide", page("decide", "請老師決定：要不要放寬重建目標；先查是搜尋卡住還是資料分不開", s, notes=notes))


if __name__ == "__main__":
    for f in (sys.argv[1:] or ["p_why", "p_stuck", "p_decide"]):
        globals()[f]()
