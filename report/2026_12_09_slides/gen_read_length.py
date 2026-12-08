"""12-09 deck page 4 (read-length): real ONT and ONT ultra-long reads over the same 400 kb of chr1, drawn as IGV
rows (a few reads each, picked as those fully inside the window with span closest to the genome N50) on one shared x axis.

Data (real): lab_report/hg008_data/2026-12-03_ont_vs_ul_read_length/reads_chr1_10.0-10.4Mb.tsv
  columns (no header): platform (ONT / ONT_UL), read name, ref start, ref end, read length.
N50: genome-wide values from the NIST FTP READMEs (GRCh38), quoted in that folder's README.md.
Drawing: BIO_DRAWING_RULES.md B (grey reads stacked downward, no read counts).
"""
from pathlib import Path

from slidekit import S, page, write_page, tag, HERE

TSV = HERE.parents[1] / "lab_report/hg008_data/2026-12-03_ont_vs_ul_read_length/reads_chr1_10.0-10.4Mb.tsv"
REG0, REG1 = 10_000_000, 10_400_000
# Genome-wide read N50 (bp), NIST FTP README via lab_report/.../2026-12-03_ont_vs_ul_read_length/README.md.
N50 = {"ONT": 35_497, "ONT_UL": 118_692}
RATIO = N50["ONT_UL"] / N50["ONT"]
assert f"{RATIO:.1f}" == "3.3", RATIO

reads = {"ONT": [], "ONT_UL": []}
for line in Path(TSV).read_text().splitlines():
    plat, _name, a, b, _ln = line.split("\t")
    reads[plat].append((int(a), int(b)))

W, H = 1200, 400
s = S("read-length", W, H)
X0, X1 = 40, 1160                      # 400 kb
PX = (X1 - X0) / (REG1 - REG0)         # px per bp, shared by the axis and the reads
ROW_H, ROW_PITCH = 16, 26
GAP_BP = 12_000                        # space between two reads in one row


def xp(pos):
    return X0 + (min(max(pos, REG0), REG1) - REG0) * PX


def pick(plat, n):
    """A few real reads lying fully inside the window, the n with span closest to the platform's genome N50."""
    inside = [(a, b) for a, b in reads[plat] if a >= REG0 and b <= REG1]
    return sorted(inside, key=lambda r: abs((r[1] - r[0]) - N50[plat]))[:n]


def pack(rs):
    """IGV greedy layout: sort by start, put each read in the first row it fits."""
    rows, ends = [], []
    for a, b in sorted(rs):
        for i, e in enumerate(ends):
            if a >= e + GAP_BP:
                rows[i].append((a, b))
                ends[i] = b
                break
        else:
            rows.append([(a, b)])
            ends.append(b)
    return rows


# shared x axis on top ------------------------------------------------------------------------------------------------
AY = 70
s.text(X0, 26, "chr1 位置（kb）", "s", "start", "ink2")
s.line(X0, AY, X1, AY, c="ink2", sw=2)
for k in range(0, 401, 100):
    x = X0 + k * 1000 * PX
    s.line(x, AY, x, AY + 8, c="ink2", sw=2)
    s.text(x, AY - 10, f"{(REG0 // 1000) + k:,}", "s", "middle", "ink2")

tag(s, W - 130, 26, "實際結果", "real")


def panel(y, title, plat, n, nrows):
    rows = pack(pick(plat, n))[:nrows]
    ph = 44 + len(rows) * ROW_PITCH + 6
    s.rect(X0 - 12, y, X1 - X0 + 24, ph, "panel", r=10)
    s.text(X0, y + 28, title, "b", "start", "ink")
    top = y + 44
    for i, row in enumerate(rows):
        for a, b in row:
            s.rect(xp(a), top + i * ROW_PITCH, xp(b) - xp(a), ROW_H, "line2", r=4)
    return y + ph


k = lambda v: f"{v / 1000:.0f} kb"
y = panel(88, f"ONT（N50 {k(N50['ONT'])}）", "ONT", 12, 3)
panel(y + 16, f"ONT ultra-long（N50 {k(N50['ONT_UL'])}）", "ONT_UL", 5, 3)

TITLE = f"ONT ultra-long 的 read 約是一般 ONT 的 {RATIO:.1f} 倍長"
NOTES = ("這頁是真實的 reads，取 chr1 同一段 400 kb，上面是一般 ONT，下面是 ONT ultra-long。"
         "兩份資料都來自第 23 代的同一批細胞，ultra-long 是建庫時盡量不打斷 DNA 的做法。"
         "每一條灰色橫條是一條真實的 read，各挑幾條長度接近 N50 的來看，兩個區塊共用上面同一條座標。"
         "可以看到上面的 read 短，下面的 read 長很多。"
         "全基因體的 read N50，一般 ONT 是 35 kb，ultra-long 是 119 kb，大約長 3.3 倍。")

write_page("read-length", page("read-length", TITLE, s, notes=NOTES))
