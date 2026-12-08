"""12-02 deck page 4 (tree-clarify): both HG008 trees are HG008 trees; they differ only in which branches the
119 single cells verified.

Left = the 8-clone tree of page 2 panel 3, drawn as circles and arrows like the right tree. Right = the page-3 linear tree.
Branch status: lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md section 2 (lines 41-60):
  7 clones except 3 (3E4): 111 carriers -> supported; {SC14,SC24,SC28,SC9}=4,5,6,8: 48 -> supported;
  {SC14,SC28}=4,6: 16 -> supported; {2D6,2E6}=1,2: 0 carriers, 14 uncertain; {SC24,SC9}=5,8: 0 carriers;
  6 clones except 3E4,SC6 (=3,7): 4 SNVs, not tested -> SC6 (7) position unresolved.
  3E4 private: 1 carrier / 8 uncertain by threshold; post hoc the 8 non-7-clone cells carry 22-62% (section 3) -> "部分".
Clone numbers: 1=2D6 2=2E6 3=3E4 4=SC14 5=SC24 6=SC28 7=SC6 8=SC9. No SNV counts on this page (two filters not aligned).
"""
from slidekit import S, page, write_page, tag, lib

W, H = 1200, 500
s = S("tree-clarify", W, H)
PH = 402                      # panel height
LP, RP0 = 620, 712            # left panel width, right panel start
s.rect(0, 0, LP, PH, "panel", r=12)
s.rect(RP0, 0, W - RP0, PH, "panel", r=12)
s.text(20, 36, "8 株建的完整樹", "h", "start", "ink")
s.text(RP0 + 20, 36, "只留單細胞驗證到的分支", "h", "start", "ink")
tag(s, W - 130, 34, "實際結果", "real")

GAPC = "unphased"             # dashed = not verified
SW = 5


def clone(x, y, n, r=20):
    s.circle(x, y, r, "normal", "cellline", 2)
    s.text(x, y + 7, str(n), "n", "middle", "ink")


# left: the same circle-and-arrow drawing as the right tree, top to bottom --------------------------------------
import math

R = 26


def link(p, q, rp, rq, c, dash=False):
    """Arrow from circle p (radius rp) to circle q (radius rq), trimmed to the circle edges."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    d = math.hypot(dx, dy)
    ux, uy = dx / d, dy / d
    s.arrow(p[0] + ux * (rp + 2), p[1] + uy * (rp + 2), q[0] - ux * (rq + 4), q[1] - uy * (rq + 4),
            c=c, sw=SW, head=12, dash=dash)


def colored(xy, col):
    s.circle(xy[0], xy[1], R, col, None, op=0.25)
    s.circle(xy[0], xy[1], R, None, col, 4)


def leafc(xy, label, dashed=False):
    s.circle(xy[0], xy[1], R, "on", "line2", 3, dash=dashed)
    s.text(xy[0], xy[1] + 7, label, "n", "middle", "ink")


LMC, L3, LG = (150, 72), (60, 148), (230, 148)          # levels 0-1
L7, LU = (130, 222), (330, 222)                         # level 2: 7 and the untested 6-clone layer
LC, LPU = (230, 296), (420, 296)                        # level 3: 1,2 and the 48-cell layer
LY, LF = (360, 370), (490, 370)                         # level 4: 16-cell layer (4,6) and 5,8

link(LMC, L3, 22, R, "line2")                           # 3: partial
link(LMC, LG, 22, R, "c1")                              # 111 cells
link(LG, L7, R, R, GAPC, dash=True)                     # 7: position unresolved
link(LG, LU, R, R, GAPC, dash=True)                     # 6-clone layer: not tested
link(LU, LC, R, R, GAPC, dash=True)                     # 1,2: 0 carriers
link(LU, LPU, R, R, "c2")                               # 48 cells
link(LPU, LY, R, R, "c3")                               # 16 cells
link(LPU, LF, R, R, GAPC, dash=True)                    # 5,8: 0 carriers

s.circle(LMC[0], LMC[1], 22, "on", "cellline", 2.2)
s.text(LMC[0] + 36, LMC[1] + 7, "main clone", "b", "start", "ink")
leafc(L3, "3")
s.text(L3[0], L3[1] + R + 26, "部分", "s", "middle", "ink2")
s.text(L3[0], L3[1] + R + 50, "8 顆", "s", "middle", "ink2")
leafc(L7, "7")
s.text(L7[0] + R + 10, L7[1] + 7, "位置未定", "s", "start", "mute")
s.circle(LU[0], LU[1], R, "on", GAPC, 3, dash=True)
s.text(LU[0] + R + 14, LU[1] + 2, "? 未測", "s", "start", "mute")
leafc(LC, "", dashed=True)
s.text(LC[0] - R - 10, LC[1] - 2, "1、2 號株", "s", "end", "ink")
s.text(LC[0] - R - 10, LC[1] + 22, "? 0 顆", "s", "end", "mute")
leafc(LF, "", dashed=True)
s.text(LF[0] + R + 10, LF[1] - 2, "5、8 號株", "s", "start", "ink")
s.text(LF[0] + R + 10, LF[1] + 22, "? 0 顆", "s", "start", "mute")
for xy, col, n, members, side in [(LG, "c1", "111 顆", "1、2、4、5、6、7、8 號", 1),
                                  (LPU, "c2", "48 顆", "4、5、6、8 號", 1),
                                  (LY, "c3", "16 顆", "4、6 號", -1)]:
    colored(xy, col)
    if side > 0:
        s.text(xy[0] + R + 14, xy[1] - 2, "✓", "b", "start", "stok")
        s.text(xy[0] + R + 36, xy[1] - 2, n, "b", "start", "ink")
        s.text(xy[0] + R + 14, xy[1] + 24, members, "s", "start", "ink2")
    else:
        s.text(xy[0] - R - 14, xy[1] - 2, n, "b", "end", "ink")
        s.text(xy[0] - R - 22 - lib.width(n, 20), xy[1] - 2, "✓", "b", "end", "stok")
        s.text(xy[0] - R - 14, xy[1] + 24, members, "s", "end", "ink2")

# middle arrow ------------------------------------------------------------------------------------------------------
s.arrow(LP + 12, 200, RP0 - 12, 200, c="ink2", sw=5, head=14)
for i, t in enumerate(["收合", "未驗證", "的分支"]):
    s.text((LP + RP0) / 2, 246 + i * 26, t, "s", "middle", "ink2")

# right: linear tree ------------------------------------------------------------------------------------------------
mc, g3 = (822, 86), (762, 196)
chain = [((902, 160), "c1", "111 顆", "1、2、4、5、6、7、8 號"),
         ((902, 250), "c2", "48 顆", "4、5、6、8 號"),
         ((902, 340), "c3", "16 顆", "4、6 號")]
s.circle(mc[0], mc[1], 24, "on", "cellline", 2.2)
s.text(mc[0] + 40, mc[1] - 6, "main clone", "b", "start", "ink")
s.arrow(mc[0] - 16, mc[1] + 24, g3[0] + 12, g3[1] - R - 4, c="line2", sw=SW, head=12)
s.circle(g3[0], g3[1], R, "on", "line2", 3)
s.text(g3[0], g3[1] + 7, "3", "n", "middle", "ink")
s.text(g3[0], g3[1] + R + 28, "3 號株", "b", "middle", "ink")
s.text(g3[0], g3[1] + R + 54, "部分 8 顆", "s", "middle", "ink2")
prev = (mc[0] + 16, mc[1] + 24)
for i, ((x, y), col, n, members) in enumerate(chain):
    start = prev if i == 0 else (x, prev[1])
    s.arrow(start[0], start[1], x if i else x - 12, y - R - 4, c=col, sw=SW, head=12)
    s.circle(x, y, R, col, None, op=0.25)
    s.circle(x, y, R, None, col, 4)
    s.text(x + R + 14, y - 2, "✓", "b", "start", "stok")
    s.text(x + R + 36, y - 2, n, "b", "start", "ink")
    s.text(x + R + 14, y + 24, members, "s", "start", "ink2")
    prev = (x, y + R)

# legend ----------------------------------------------------------------------------------------------------------
Y = 430
s.line(20, Y - 6, 70, Y - 6, c="ink2", sw=SW)
s.text(82, Y, "實線＝單細胞支持", "s", "start", "ink")
s.line(270, Y - 6, 320, Y - 6, c=GAPC, sw=SW, dash=True)
s.text(332, Y, "虛線＝未驗證", "s", "start", "ink")
s.text(500, Y, "顆＝帶這分支的單細胞數（共 119 顆）", "s", "start", "ink2")
s.text(880, Y, "同色＝同一分支", "s", "start", "ink2")

# conclusion strip ------------------------------------------------------------------------------------------------
s.rect(0, 446, W, 52, "hl", r=8)
s.text(W / 2, 480, "真實樹最可能像左邊；末端分叉單細胞找不到帶者，無法判斷，不是被否定", "b", "middle", "ink")

TITLE = "兩棵都是 HG008 樹：差在單細胞有沒有驗證到分支"
NOTES = ("最後澄清一下，這兩棵都是 HG008 的樹。左邊是用 8 株建的完整樹，就是第 2 頁第三格那棵。"
         "右邊只留 119 顆單細胞驗證到的分支：除了 3 號的 7 株有 111 顆細胞帶，其中 48 顆帶 4、5、6、8 號那層，再其中 16 顆帶 4、6 號那層。"
         "左右同一層用同一個顏色。左邊的虛線是單細胞驗證不到的地方：1、2 號這對和 5、8 號這對，細胞裡找不到帶者；除了 3、7 號的那層只有很少的 SNV，沒有測，所以 7 號的位置也還不確定。"
         "把這些虛線收合起來，就變成右邊的直線，main clone 外面只看得到 3 個 clone，第 3 頁畫的就是右邊這棵。"
         "3 號株我畫成灰色實線、標部分：有 8 顆細胞帶一部分 3 號株專屬的 SNV，但沒有達到帶者門檻。"
         "虛線不代表錯，只是單細胞無法判斷；真實的樹最可能像左邊。")

write_page("tree-clarify", page("tree-clarify", TITLE, s, notes=NOTES))
