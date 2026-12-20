"""12-16 deck page hp-info: HP1-1 / HP2-1 are already in the per-SNV HP counts (user 2026-12-20: 「要怎麼解釋我的hp分向算是有hp1,hp2,hp2-1,hp1-1的資訊在了?」「幫我把這個解釋做成一頁簡報」).

Top (示意, drawn reads = the numbers): SNV on HP1: 6 alt = HP1-1, 2 ref = HP1, 8 HP2 reads unused; CCF = 6/8. SNV on HP2: 4 alt = HP2-1, 4 ref = HP2; CCF = 4/8.
Bottom strip (read-level tag vs per-SNV record, 11 / 10 / 01) removed by user comment 2026-12-20.
CCF = HP1-1 / (HP1-1 + HP1) holds at purity 1 and copy number 1+1 (the data_hp.tsv counts ref_hp*, alt_hp*, snv_hp). HP2 SNV = cyan star (ICONS.md).
"""
from slidekit import COLORS, S, page, tag, write_page

W, H, PW, ST = 1200, 530, 590, 19
HP11, HP21 = "#3FA535", COLORS["c6"]                   # HP1-1 green as on hp-cluster / read-pairs
s = S("hp-info", W, H)


def hexline(x1, y, x2, col, sw=4.5):
    s.raw(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" stroke="{col}" stroke-width="{sw}" stroke-linecap="round"/>')


def label(x, y, text, col, anchor="start", cls="b"):
    s.raw(f'<text x="{x}" y="{y}" text-anchor="{anchor}" class="{cls}" style="fill:{col}">{text}</text>')


def site(x, y, on, r=7):
    s.circle(x, y, r + 1, "mut") if on else s.circle(x, y, r, "on", "mut", 2)


def hap(x0, y, k, nalt):
    """One haplotype with 8 reads; nalt None = the SNV is on the other one."""
    a, b, sx = x0 + 84, x0 + 384, x0 + 234
    col, acol = COLORS[f"hp{k}"], (HP11, HP21)[k - 1]
    s.text(x0 + 70, y + 7, f"HP{k}", "b", "end", f"hp{k}"); s.bar(a, y, b - a, f"hp{k}", 14)
    if nalt is not None:
        s.star(sx, y, 14, "mut" if k == 1 else "c5")
    for j in range(8):
        yy, x1, x2 = y + 26 + j * ST, a + (j * 37) % 40, b - (j * 23) % 40
        if nalt is None:
            s.line(x1, yy, x2, yy, f"hp{k}", 4, op=.3); s.circle(sx, yy, 6, "on", "line2", 1.5)
        else:
            hexline(x1, yy, x2, acol if j < nalt else col, 6 if j < nalt else 4); site(sx, yy, j < nalt)
    mid = lambda i, n: y + 26 + (i + (n - 1) / 2) * ST + 7
    if nalt is None:
        s.text(b + 14, mid(0, 8), "沒用到", "b", "start", "mute")
    else:
        label(b + 14, mid(0, nalt), f"HP{k}-1：{nalt} 條", acol); label(b + 14, mid(nalt, 8 - nalt), f"HP{k}：{8 - nalt} 條", col)


def formula(x0, k, n):
    acol, col = (HP11, HP21)[k - 1], COLORS[f"hp{k}"]
    s.raw(f'<text x="{x0 + PW / 2}" y="500" text-anchor="middle" class="h">CCF ＝ <tspan fill="{acol}">HP{k}-1</tspan> ÷（<tspan fill="{acol}">HP{k}-1</tspan>＋<tspan fill="{col}">HP{k}</tspan>）＝ {n}／8</text>')


for x0, k, n in ((0, 1, 6), (W - PW, 2, 4)):
    s.rect(x0, 0, PW, H, "panel", r=14)
    s.text(x0 + 30, 36, f"SNV 在 HP{k}", "big", "start", "ink")
    hap(x0, 76, 1, n if k == 1 else None); hap(x0, 278, 2, n if k == 2 else None); formula(x0, k, n)
    tag(s, x0 + PW - 84, 34, "示意", "demo")
site(340, 27, True); s.text(352, 34, "alt", "s", "start", "ink"); site(410, 27, False); s.text(422, 34, "ref", "s", "start", "ink")

NOTES = ("這頁說明我們的 HP 資訊已經包含 HP1、HP2、HP1-1、HP2-1。HP1-1 的意思是 read 來自 HP1，而且帶突變；HP2-1 同理。"
         "我們沒有直接用這兩個標籤，但是每個 SNV 都記了 read 來自哪一條 HP、有沒有帶突變，所以資訊是一樣的。"
         "左邊是 SNV 在 HP1 的例子：帶突變的 6 條就是 HP1-1，沒帶的 2 條是 HP1，CCF 就是 6 除以 8；HP2 的 read 和這個突變無關，算 CCF 時不用。"
         "右邊是 SNV 在 HP2 的例子，反過來，帶突變的 4 條是 HP2-1，CCF 是 4 除以 8。這個算法適用 purity 1、拷貝數 1+1。"
         "兩格的條數是示意。")
write_page("hp-info", page("hp-info", "HP 分相：HP1-1、HP2-1 的資訊已經包含在內", s, notes=NOTES))
