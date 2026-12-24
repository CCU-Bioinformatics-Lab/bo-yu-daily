"""second-event: what a second event at the same position can do, CONIPHER (left) vs diplosim (right). Pure picture, main clone only.

Row 1: LOH, then a gain on what is left: CONIPHER allows one copy-number event per position (crossed out), diplosim does both.
Row 2: WGD: CONIPHER stops at 2+2, diplosim can lose one copy afterwards.
2026-12-24: rebuilt from the live page. The user went back to this version on 2026-12-12 (BRIEF.md) after its script had been overwritten
by the three-row version, which is kept in gen_second_event_evidence.py (not on a page; running it overwrites this page).
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 620
s = S("second-event", W, H)
GAP = {2: 26, 3: 22, 4: 18}                 # bar spacing by bar count
SNV = {"hp1": (-14, "mut"), "hp2": (18, "c5")}   # x offset and star colour on each haplotype


def cell(x, y, *bars):
    n = len(bars)
    icons.hp_cell(s, x, y, 60, [(b, [] if b == "gone" else [(SNV[b][0], 10 if n == 2 else 9, SNV[b][1])]) for b in bars], 88, 12, GAP[n])


Y1, Y2 = 200, 450
for x, w in ((10, 465), (495, 695)):
    s.rect(x, Y1 - 107, w, 214, "panel", r=14)
for x, w in ((10, 465), (495, 695)):
    s.rect(x, Y2 - 107, w, 214, "panel", r=14)
for x, name in ((242.5, "CONIPHER"), (842.5, "diplosim")):
    s.text(x, 44, name, "big", "middle", "ink")
    s.text(x, 80, "main clone", "h", "middle", "c1")
s.line(485, 24, 485, 563, "ink", 4)

# row 1: LOH, then gain
cell(84, Y1, "hp1", "hp2")
icons.event_step(s, 84, 294, Y1, "LOH")
cell(294, Y1, "hp1", "gone")
icons.blocked_event(s, 360, 422, Y1, "gain")
cell(570, Y1, "hp1", "hp2")
icons.event_step(s, 570, 835, Y1, "LOH")
cell(835, Y1, "hp1", "gone")
icons.event_step(s, 835, 1108, Y1, "gain")
cell(1108, Y1, "hp1", "hp1", "gone")

# row 2: WGD, then loss
cell(100, Y2, "hp1", "hp2")
icons.event_step(s, 100, 370, Y2, "WGD")
cell(370, Y2, "hp1", "hp1", "hp2", "hp2")
cell(570, Y2, "hp1", "hp2")
icons.event_step(s, 570, 835, Y2, "WGD")
cell(835, Y2, "hp1", "hp1", "hp2", "hp2")
icons.event_step(s, 835, 1108, Y2, "loss")
cell(1108, Y2, "hp1", "hp1", "hp2", "gone")

for x, hp in ((420, "hp1"), (590, "hp2")):
    s.bar(x, 600, 56, hp, 12)
    s.text(x + 66, 608, hp.upper(), "b", "start", hp)

LABEL = "同一位置的第二次事件、WGD 之後再丟拷貝：CONIPHER vs diplosim"
NOTES = ("這頁左邊是 CONIPHER，右邊是 diplosim，畫的都是 main clone 裡的事件，上下兩列各比一件事。"
         "圓圈是一顆細胞，藍色是 HP1、橘色是 HP2，紅星是 HP1 上的 SNV，青色星是 HP2 上的 SNV。"
         "上面一列：細胞先發生 LOH，橘色 HP2 不見了，紅色虛線框是它原本的位置。"
         "CONIPHER 到這裡就停了，同一個位置不會再有第二次事件，所以後面的 gain 是灰色、打叉。"
         "diplosim 可以再來一次：剩下的藍色 HP1 再 gain 一條，變成兩條藍，紅星也跟著複製。"
         "下面一列：兩邊都先發生 WGD，一條藍一條橘變成兩條藍兩條橘。"
         "CONIPHER 停在這裡，全部拷貝都留著；diplosim 之後還會丟掉一條，這裡是丟掉一條橘色，變成兩條藍一條橘，丟掉那條的青色星也一起不見。")

html = page("second-event", "第二次事件", s, notes=NOTES, label=LABEL)
assert html.count("width:1481px") == 1
write_page("second-event", html.replace("width:1481px", "width:1480px"))    # figure width of the live page
