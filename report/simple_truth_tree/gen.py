#!/usr/bin/env python3
"""Draw the simplest truth tree (4 sampled cells, 10 SNVs) and its expected bulk HP counts.

Writes index.html next to this file. All numbers are expected values computed here
(purity 1, no CNA, depth 60); they are not diplosim output.
"""
import csv
import math
from fractions import Fraction as F
from pathlib import Path

DEPTH = 60
HP = {1: 1, 2: 2, 3: 1, 4: 2, 5: 1, 6: 2, 7: 1, 8: 2, 9: 1, 10: 2}          # SNV -> haplotype
EDGE = {1: 'A', 2: 'A', 3: 'A', 4: 'B', 5: 'B', 6: 'B', 7: 'C', 8: 'C', 9: 'D', 10: 'D'}
CELLS = [('①', 'A', {'A'}), ('②', 'B', {'A', 'B'}), ('③', 'C', {'A', 'B', 'C'}), ('④', 'D', {'A', 'B', 'D'})]  # name, node, groups
CIRC = {'A': 'a', 'B': 'b', 'C': 'c', 'D': 'd'}


def counts():
    per_copy = F(DEPTH, 2 * len(CELLS))
    rows = {}
    for s in range(1, 11):
        c = {'HP1_REF': 0, 'HP1_ALT': 0, 'HP2_REF': 0, 'HP2_ALT': 0}
        n_cells = 0
        for _, _, groups in CELLS:
            has = EDGE[s] in groups
            n_cells += has
            for k in (1, 2):
                c[f'HP{k}_' + ('ALT' if has and k == HP[s] else 'REF')] += per_copy
        rows[s] = {k: float(v) for k, v in c.items()} | {'n': n_cells}
    return rows


ROWS = counts()
NC = len(CELLS)
PER_COPY = DEPTH / (2 * NC)


def fmt(v):
    return f'{v:g}'


def pct(v):
    return f'{v * 100:g}%'


def star(x, y, r, cls='snv'):
    pts = []
    for i in range(10):
        a = -math.pi / 2 + i * math.pi / 5
        rr = r if i % 2 == 0 else r * 0.45
        pts.append(f'{x + rr * math.cos(a):.1f},{y + rr * math.sin(a):.1f}')
    return f'<polygon class="{cls}" points="{" ".join(pts)}"/>'


def chip(x, y, s):
    k = HP[s]
    return (f'<rect class="hp{k}" x="{x}" y="{y - 9}" width="30" height="18" rx="4"/>'
            f'<text class="chipt" x="{x + 15}" y="{y + 4}" text-anchor="middle">S{s}</text>')


def edge_chips(x, y, snvs):
    """Two rows beside an edge: SNVs new on HP1, SNVs new on HP2."""
    out = []
    for row, k in enumerate((1, 2)):
        yy = y - 11 + row * 22
        out.append(f'<text class="t-hp{k} small b" x="{x}" y="{yy + 4}">HP{k}</text>')
        for j, s in enumerate([s for s in snvs if HP[s] == k]):
            out.append(chip(x + 32 + j * 34, yy, s))
    return ''.join(out)


def cell(cx, cy, name, groups, node):
    out = [f'<ellipse class="cell" cx="{cx}" cy="{cy}" rx="150" ry="46"/>']
    for k, dy in ((1, -11), (2, 11)):
        out.append(f'<rect class="hp{k}" x="{cx - 110}" y="{cy + dy - 4}" width="220" height="8" rx="4"/>')
        out.append(f'<text class="t-hp{k} tiny b" x="{cx - 116}" y="{cy + dy + 3}" text-anchor="end">HP{k}</text>')
    for s in range(1, 11):
        if EDGE[s] in groups:
            x = cx - 99 + 22 * (s - 1)
            dy = -11 if HP[s] == 1 else 11
            out.append(star(x, cy + dy, 7))
            out.append(f'<text class="tiny" x="{x}" y="{cy + (-23 if HP[s] == 1 else 31)}" text-anchor="middle">S{s}</text>')
    out.append(f'<text class="b" x="{cx}" y="{cy - 56}" text-anchor="middle">取樣細胞 {name}'
               f'<tspan class="muted n"> · 佔樣本 1/{NC} · 來自 {node}</tspan></text>')
    return ''.join(out)


def fig_tree():
    R = (480, 36); A = (480, 150); B = (480, 300); C = (290, 430); D = (670, 430)
    o = ['<svg viewBox="0 0 960 612" role="img" aria-labelledby="t1">',
         '<title id="t1">真值樹：正常細胞到 A，A 到 B，B 分出 C 和 D；四顆取樣細胞各接在 A、B、C、D</title>',
         '<defs><marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
         '<path class="arrow" d="M0,0 L10,5 L0,10 z"/></marker></defs>']

    def edge(p, q, rp, rq):
        dx, dy = q[0] - p[0], q[1] - p[1]; L = math.hypot(dx, dy)
        x1, y1 = p[0] + dx / L * rp, p[1] + dy / L * rp
        x2, y2 = q[0] - dx / L * (rq + 3), q[1] - dy / L * (rq + 3)
        return f'<line class="edge" x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" marker-end="url(#ar)"/>'

    o += [edge(R, A, 14, 22), edge(A, B, 22, 22), edge(B, C, 22, 22), edge(B, D, 22, 22)]
    # sampled cells attach to the node with the same genotype
    o += ['<line class="attach" x1="340" y1="150" x2="456" y2="150"/>',
          '<line class="attach" x1="504" y1="300" x2="624" y2="300"/>',
          '<line class="attach" x1="290" y1="454" x2="290" y2="492"/>',
          '<line class="attach" x1="670" y1="454" x2="670" y2="492"/>']
    o += [edge_chips(506, 93, [1, 2, 3]), edge_chips(506, 225, [4, 5, 6]),
          edge_chips(262, 365, [7, 8]), edge_chips(606, 365, [9, 10])]
    o.append(f'<circle class="normal" cx="{R[0]}" cy="{R[1]}" r="14"/>')
    o.append(f'<text class="muted" x="{R[0] + 24}" y="{R[1] + 5}">正常細胞（purity 1，不在樣本裡）</text>')
    for name, (x, y), cls in (('A', A, 'ca'), ('B', B, 'cb'), ('C', C, 'cc'), ('D', D, 'cd')):
        o.append(f'<circle class="{cls}" cx="{x}" cy="{y}" r="22"/>')
        o.append(f'<text class="nodet {cls}t" x="{x}" y="{y + 6}" text-anchor="middle">{name}</text>')
    o.append(f'<text class="b t-ca" x="512" y="{A[1] - 4}">CCF 100%</text>')
    o.append(f'<text class="b t-cb" x="512" y="{B[1] - 12}">CCF 75%</text>')
    o.append(f'<text class="b t-cc" x="258" y="{C[1] + 5}" text-anchor="end">CCF 25%</text>')
    o.append(f'<text class="b t-cd" x="702" y="{D[1] + 5}">CCF 25%</text>')
    for (name, node, groups), (cx, cy) in zip(CELLS, ((190, 150), (775, 300), (290, 540), (670, 540))):
        o.append(cell(cx, cy, name, groups, node))
    o.append('</svg>')
    return ''.join(o)


def fig_mix():
    x0, dx = 250, 62
    o = ['<svg viewBox="0 0 960 398" role="img" aria-labelledby="t2">',
         '<title id="t2">四顆細胞混合後的 8 條染色體 copy，以及每個 SNV 位置有幾條帶 alt</title>']
    for s in range(1, 11):
        x = x0 + 31 + dx * (s - 1)
        o.append(f'<text class="b" x="{x}" y="30" text-anchor="middle">S{s}</text>')
        o.append(f'<text class="tiny t-c{CIRC[EDGE[s]]}" x="{x}" y="44" text-anchor="middle">{EDGE[s]} 的 clone</text>')
        o.append(f'<text class="tiny t-c{CIRC[EDGE[s]]}" x="{x}" y="56" text-anchor="middle">群突變</text>')
        o.append(f'<line class="grid" x1="{x}" y1="62" x2="{x}" y2="316"/>')
    ys = {1: (74, 104, 134, 164), 2: (210, 240, 270, 300)}
    for k in (1, 2):
        for (name, node, groups), y in zip(CELLS, ys[k]):
            o.append(f'<circle class="c{CIRC[node]}" cx="150" cy="{y}" r="11"/>')
            o.append(f'<text class="c{CIRC[node]}t small b" x="150" y="{y + 4}" text-anchor="middle">{name}</text>')
            o.append(f'<text class="t-hp{k} b" x="236" y="{y + 5}" text-anchor="end">HP{k}</text>')
            o.append(f'<text class="muted small" x="132" y="{y + 4}" text-anchor="end">細胞</text>')
            o.append(f'<rect class="hp{k}" x="{x0}" y="{y - 5}" width="{dx * 10}" height="10" rx="5"/>')
            for s in range(1, 11):
                x = x0 + 31 + dx * (s - 1)
                if EDGE[s] in groups and HP[s] == k:
                    o.append(star(x, y, 9))
                else:
                    o.append(f'<circle class="ref" cx="{x}" cy="{y}" r="3.2"/>')
    o.append(f'<line class="rule" x1="{x0}" y1="322" x2="{x0 + dx * 10}" y2="322"/>')
    o.append(f'<text class="muted" x="236" y="346" text-anchor="end">帶 alt 的 copy ÷ {2 * NC} 條</text>')
    o.append('<text class="muted" x="236" y="374" text-anchor="end">預期 VAF</text>')
    for s in range(1, 11):
        x = x0 + 31 + dx * (s - 1)
        n = ROWS[s]['n']
        o.append(f'<text class="num" x="{x}" y="346" text-anchor="middle">{n}/{2 * NC}</text>')
        o.append(f'<text class="num b" x="{x}" y="374" text-anchor="middle">{pct(n / (2 * NC))}</text>')
    o.append('</svg>')
    return ''.join(o)


def fig_counts():
    x0, px = 150, 9
    o = ['<svg viewBox="0 0 960 452" role="img" aria-labelledby="t3">',
         '<title id="t3">10 個 SNV 在深度 60 時的四欄 HP 計數期望值</title>']
    o.append(f'<text class="t-hp1 b" x="{x0 + 135}" y="22" text-anchor="middle">來自 HP1 的 30 條 read</text>')
    o.append(f'<text class="t-hp2 b" x="{x0 + 405}" y="22" text-anchor="middle">來自 HP2 的 30 條 read</text>')
    for t in range(0, 61, 10):
        x = x0 + t * px
        o.append(f'<line class="{"rule" if t == 30 else "grid"}" x1="{x}" y1="32" x2="{x}" y2="414"/>')
        o.append(f'<text class="muted small num" x="{x}" y="432" text-anchor="middle">{t}</text>')
    o.append(f'<text class="muted small" x="{x0 + 270}" y="448" text-anchor="middle">read 數（總深度 60）</text>')
    for lab, x in (('alt 合計', 742), ('VAF', 822), ('CCF', 900)):
        o.append(f'<text class="muted small b" x="{x}" y="46" text-anchor="middle">{lab}</text>')
    for s in range(1, 11):
        r = ROWS[s]; y = 58 + 36 * (s - 1); k = HP[s]
        o.append(f'<text class="b" x="18" y="{y + 16}">S{s}</text>')
        o.append(f'<circle class="c{CIRC[EDGE[s]]}" cx="66" cy="{y + 11}" r="9"/>')
        o.append(f'<text class="c{CIRC[EDGE[s]]}t tiny b" x="66" y="{y + 14.5}" text-anchor="middle">{EDGE[s]}</text>')
        o.append(f'<rect class="hp{k}" x="88" y="{y + 2}" width="36" height="18" rx="4"/>')
        o.append(f'<text class="chipt" x="106" y="{y + 15}" text-anchor="middle">HP{k}</text>')
        x = x0
        for key, cls, tcls in (('HP1_REF', 'hp1', 'on-dark'), ('HP1_ALT', 'hp1a', 'on-light'),
                               ('HP2_REF', 'hp2', 'on-dark'), ('HP2_ALT', 'hp2a', 'on-light')):
            w = r[key] * px
            if w:
                o.append(f'<rect class="{cls} seg" x="{x}" y="{y}" width="{w}" height="22"/>')
                o.append(f'<text class="{tcls} num small b" x="{x + w / 2}" y="{y + 15.5}" text-anchor="middle">{fmt(r[key])}</text>')
                if key.endswith('ALT'):
                    o.append(star(x + 12, y + 11, 6))
            x += w
        alt = r['HP1_ALT'] + r['HP2_ALT']
        o.append(f'<text class="num b" x="742" y="{y + 16}" text-anchor="middle">{fmt(alt)}</text>')
        o.append(f'<text class="num" x="822" y="{y + 16}" text-anchor="middle">{pct(alt / DEPTH)}</text>')
        o.append(f'<text class="num" x="900" y="{y + 16}" text-anchor="middle">{pct(r["n"] / NC)}</text>')
    o.append('</svg>')
    return ''.join(o)


HG_TAB = Path(__file__).resolve().parents[2] / 'lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/tables'
HG_CLONES = ['2D6', '2E6', '3E4', 'SC14', 'SC24', 'SC28', 'SC6', 'SC9']


def hg008():
    """Measured numbers and two real example pairs from the HG008 lab report tables."""
    with open(HG_TAB / 'summary.tsv') as fh:
        summ = next(r for r in csv.DictReader(fh, delimiter='\t') if r['group'] == 'truncal')
    ex = {}
    with open(HG_TAB / 'pair_calls.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if (r['group'] == 'truncal' and r['n_informative'] == '8' and r['consistent'] == 'yes'
                    and 1_000 <= int(r['dist']) < 10_000):
                ex.setdefault('cis' if r['n_cis'] == '8' else 'trans', r)
            if len(ex) == 2:
                break
    return summ, ex


def example_pair():
    """Per-clone haplotype of one real trunk pair (tools/hg008_example_pair_hap.py).
    SNV1 = the SNV on hap1, SNV2 = the SNV on hap2, to read like S1 / S2 of the simulated tree."""
    with open(HG_TAB / 'example_pair_hap.tsv') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    r0 = rows[0]
    first_is_hap1 = r0['giab_hap_pos1'] == '1'
    pos = (int(r0['pos1']), int(r0['pos2'])) if first_is_hap1 else (int(r0['pos2']), int(r0['pos1']))
    cols = ('hap_pos1_in_clone', 'hap_pos2_in_clone') if first_is_hap1 else ('hap_pos2_in_clone', 'hap_pos1_in_clone')
    per = {r['deck_letter']: (int(r[cols[0]]), int(r[cols[1]])) for r in rows}
    return dict(chrom=r0['chrom'], pos=pos, dist=abs(pos[0] - pos[1]), per=per,
                anchors=min(int(r['n_anchors']) for r in rows), n_same=sum(v == (1, 2) for v in per.values()))


def mini(x, y, hp_a, hp_b):
    """One cell: HP1 bar on top, HP2 bar below, and a pair of SNVs. hp_a / hp_b = haplotype of the left / right SNV."""
    o = [f'<rect class="cell" x="{x}" y="{y}" width="48" height="34" rx="9"/>']
    for k, dy in ((1, 11), (2, 23)):
        o.append(f'<rect class="hp{k}" x="{x + 6}" y="{y + dy - 3}" width="36" height="6" rx="3"/>')
    o.append(star(x + 17, y + (11 if hp_a == 1 else 23), 5.5))
    o.append(star(x + 31, y + (11 if hp_b == 1 else 23), 5.5))
    return ''.join(o)


def fig_hg008():
    """Left: HG008 reference clone tree (lab_report 2026-11-07) with one real trunk SNV pair carried to
    all 8 clones. Right: the simulated tree with trunk SNVs S1 and S2 carried to all 4 cells."""
    summ, ex = hg008()
    comp, ok = int(summ['comparable_pairs']), int(summ['consistent'])
    cis, trans, bad = int(summ['consistent_cis']), int(summ['consistent_trans']), int(summ['discordant'])
    e = example_pair()
    assert e['n_same'] == 8, 'the figure says all 8 clones show SNV1 on HP1 and SNV2 on HP2'
    o = ['<svg viewBox="0 0 960 528" role="img" aria-labelledby="t4">',
         '<title id="t4">左：HG008 的 8 株 clone 參考樹，主幹上一對不同條的 SNV 傳到 8 株後仍是不同條；右：模擬真值樹，S1 與 S2 傳到 4 顆細胞後仍是不同條</title>',
         '<line class="grid" x1="492" y1="8" x2="492" y2="520"/>',
         '<text class="b big" x="20" y="26">資料實測：HG008</text>',
         '<text class="muted small" x="20" y="44">8 株單細胞衍生的 clone，各自用 long read 定相</text>',
         '<text class="b big" x="512" y="26">設計值：模擬真值樹</text>',
         '<text class="muted small" x="512" y="44">4 顆取樣細胞，後代原樣繼承祖先的 SNV 與 HP</text>']

    def line(p, q, cls='edge thin'):
        return f'<line class="{cls}" x1="{p[0]}" y1="{p[1]}" x2="{q[0]}" y2="{q[1]}"/>'

    # --- HG008 reference tree, drawn like the 2026-11-18 weekly deck (slide "ref-tree", gen_ref.py clone_tree):
    # common ancestor on top; H down-left (dashed); G A B down-right; E F and C D straight below.
    # Clone letters as in that deck: A 2D6, B 2E6, C SC14, D SC28, E SC24, F SC9, G SC6, H 3E4.
    rr = 22
    root, gH, g2, g3, g4 = (170, 96), (70, 172), (250, 172), (250, 250), (250, 328)

    def arrow(p, q, cls):
        dx, dy = q[0] - p[0], q[1] - p[1]; L = math.hypot(dx, dy); ux, uy = dx / L, dy / L
        tip = (q[0], q[1]); base = (q[0] - ux * 9, q[1] - uy * 9)
        pts = f'{tip[0]:.1f},{tip[1]:.1f} {base[0] - uy * 5:.1f},{base[1] + ux * 5:.1f} {base[0] + uy * 5:.1f},{base[1] - ux * 5:.1f}'
        return (f'<line class="s-{cls}" x1="{p[0]:.1f}" y1="{p[1]:.1f}" x2="{base[0]:.1f}" y2="{base[1]:.1f}"/>'
                f'<polygon class="f-{cls}" points="{pts}"/>')

    def tube(x, top, w=9, h=20):
        r_ = w / 2
        body = f'M{x - r_} {top} L{x - r_} {top + h - r_} A{r_} {r_} 0 0 0 {x + r_} {top + h - r_} L{x + r_} {top}'
        liq = f'M{x - r_} {top + h * .45} L{x - r_} {top + h - r_} A{r_} {r_} 0 0 0 {x + r_} {top + h - r_} L{x + r_} {top + h * .45} Z'
        return (f'<path class="tubeliq" d="{liq}"/><path class="tube" d="{body}"/>'
                f'<line class="tube" x1="{x - r_ - 2}" y1="{top}" x2="{x + r_ + 2}" y2="{top}"/>')

    o.append(arrow((root[0] - 17, root[1] + 15), (gH[0] + 14, gH[1] - 20), 'l2'))
    o.append(arrow((root[0] + 17, root[1] + 15), (g2[0] - 14, g2[1] - 20), 'c1'))
    o.append(arrow((g2[0], g2[1] + rr), (g3[0], g3[1] - rr - 2), 'c2'))
    o.append(arrow((g3[0], g3[1] + rr), (g4[0], g4[1] - rr - 2), 'c3'))
    for (mx, my), cls, n, left in (((112, 134), 'l2', 792, True), ((216, 134), 'c1', 127, False),
                                    ((250, 211), 'c2', 14, False), ((250, 289), 'c3', 68, False)):
        if left:
            o.append(star(mx - 14, my - 4, 6, f'f-{cls}'))
            o.append(f'<text class="small b t-{cls}" x="{mx - 24}" y="{my}" text-anchor="end">+{n} 個 SNV</text>')
        else:
            o.append(star(mx + 16, my - 4, 6, f'f-{cls}'))
            o.append(f'<text class="small b t-{cls}" x="{mx + 26}" y="{my}">+{n} 個 SNV</text>')
    o.append(f'<circle class="grp" cx="{root[0]}" cy="{root[1]}" r="{rr}"/>')
    o.append(f'<text class="b" x="{root[0] - 30}" y="{root[1] + 5}" text-anchor="end">共同祖先</text>')
    o.append(f'<text class="small muted" x="{root[0] + 30}" y="{root[1] - 4}">8 株都有的</text>')
    o.append(f'<text class="small b muted" x="{root[0] + 30}" y="{root[1] + 13}">7,784 個 SNV</text>')
    o.append(mini(318, root[1] - 17, 1, 2))
    o.append(f'<text class="small b" x="374" y="{root[1] - 4}">SNV1 在 HP1</text>')
    o.append(f'<text class="small b" x="374" y="{root[1] + 13}">SNV2 在 HP2</text>')
    for xy, tint, letters, dashed in ((gH, None, 'H', True), (g2, 'c1', 'GAB', False), (g3, 'c2', 'EF', False),
                                     (g4, 'c3', 'CD', False)):
        x, y = xy
        if tint:
            o.append(f'<circle class="f-{tint} tint" cx="{x}" cy="{y}" r="{rr}"/>')
        o.append(f'<circle class="grp{" dash" if dashed else ""}" cx="{x}" cy="{y}" r="{rr}"/>')
        for i, _ in enumerate(letters):
            o.append(tube(x + (i - (len(letters) - 1) / 2) * 13, y - 10))
        lab = '選殖株 ' + '、'.join(letters)
        if dashed:
            o.append(f'<text class="b" x="{x}" y="{y + rr + 18}" text-anchor="middle">{lab}</text>')
            gx, gy = x - 24, y + rr + 28
        else:
            o.append(f'<text class="b" x="{x - 30}" y="{y + 5}" text-anchor="end">{lab}</text>')
            gx, gy = 328, y - 17
        for i, L_ in enumerate(letters):
            o.append(mini(gx + i * 50, gy, *e['per'][L_]))
            o.append(f'<text class="tiny b" x="{gx + i * 50 + 24}" y="{gy + 46}" text-anchor="middle">{L_}</text>')
    o.append(f'<text class="small muted" x="20" y="386">SNV1、SNV2＝{e["chrom"]} 上相距 {e["dist"] / 1000:.1f} kb 的一對主幹 SNV。</text>')
    o.append(f'<text class="small b" x="20" y="403">8 株裡有 {e["n_same"]} 株量到：SNV1 在 HP1、SNV2 在 HP2。</text>')
    o.append('<text class="small muted" x="20" y="420">樹的畫法同 11-18 週報：每個圓＝一群；虛線圓只靠「沒有 +127」定義。</text>')

    # --- simulated tree
    LY = 300
    A, B, C, D = (726, 84), (726, 160), (640, 250), (812, 250)
    o += [line(A, B), line(B, C), line(B, D)]
    cellpos = {'A': (590, 67), 'B': (838, 143), 'C': (616, LY + 6), 'D': (788, LY + 6)}
    o += [line((638, 84), (708, 84), 'attach'), line((744, 160), (838, 160), 'attach'),
          line((640, 268), (640, LY + 6), 'attach'), line((812, 268), (812, LY + 6), 'attach')]
    for name, (x, y), cls in (('A', A, 'ca'), ('B', B, 'cb'), ('C', C, 'cc'), ('D', D, 'cd')):
        o.append(f'<circle class="{cls}" cx="{x}" cy="{y}" r="17"/>')
        o.append(f'<text class="{cls}t b" x="{x}" y="{y + 5}" text-anchor="middle">{name}</text>')
    o.append(f'<text class="small b" x="{A[0] + 26}" y="{A[1] - 4}">S1 在 HP1、S2 在 HP2</text>')
    o.append(f'<text class="small muted" x="{A[0] + 26}" y="{A[1] + 12}">在 A 發生，在不同條</text>')
    for name, node, _ in CELLS:
        x, y = cellpos[node]
        o.append(mini(x, y, HP[1], HP[2]))
        o.append(f'<text class="tiny b" x="{x + 24}" y="{y + 50}" text-anchor="middle">細胞 {name}</text>')
    o.append('<text class="small b" x="512" y="403">4 顆都還是 S1 在 HP1、S2 在 HP2。</text>')

    # --- totals
    y = 452
    o.append(f'<text class="b" x="20" y="{y}">全部 {comp:,} 對主幹 SNV：<tspan class="t-ok">{ok / comp * 100:.1f}% 在每一株都相同</tspan></text>')
    x = 20
    for n, cls in ((cis, 'ok1'), (trans, 'ok2'), (bad, 'bad')):
        ww = 450 * n / comp
        o.append(f'<rect class="{cls} seg" x="{x:.1f}" y="{y + 12}" width="{ww:.1f}" height="24"/>')
        x += ww
    lxx = 20
    for n, cls, lab in ((cis, 'ok1', '都是同一條'), (trans, 'ok2', '都是不同條'), (bad, 'bad', '各株不一致')):
        o.append(f'<rect class="{cls}" x="{lxx}" y="{y + 50}" width="12" height="12" rx="2"/>')
        o.append(f'<text class="small" x="{lxx + 17}" y="{y + 60.5}">{lab} <tspan class="b num">{n:,}</tspan> 對</text>')
        lxx += 150
    o.append(f'<text class="b" x="512" y="{y}">模擬裡：<tspan class="t-ok">100% 相同</tspan><tspan class="n muted">（程式這樣設定）</tspan></text>')
    o.append(f'<rect class="ok1 seg" x="512" y="{y + 12}" width="428" height="24"/>')
    o.append(f'<text class="small muted" x="512" y="{y + 60.5}">HG008 的實測支持這個設定，不是反過來。</text>')
    o.append('</svg>')
    return ''.join(o), summ, e


def table():
    head = ['SNV', 'CLUSTER', 'ALLELE', 'REF_COUNT', 'VAR_COUNT', 'DEPTH', 'HP1_REF', 'HP1_ALT', 'HP2_REF', 'HP2_ALT', 'TRUE_VAF', 'TRUE_CCF']
    o = ['<table><thead><tr>' + ''.join(f'<th>{h}</th>' for h in head) + '</tr></thead><tbody>']
    for s in range(1, 11):
        r = ROWS[s]; alt = r['HP1_ALT'] + r['HP2_ALT']
        cells = [f'S{s}', EDGE[s], f'HP{HP[s]}', fmt(DEPTH - alt), fmt(alt), DEPTH, fmt(r['HP1_REF']), fmt(r['HP1_ALT']),
                 fmt(r['HP2_REF']), fmt(r['HP2_ALT']), f'{alt / DEPTH:.3f}', f'{r["n"] / NC:.2f}']
        o.append('<tr>' + ''.join(f'<td>{c}</td>' for c in cells) + '</tr>')
    o.append('</tbody></table>')
    return ''.join(o)


CSS = """
/* layout: one reading column; three figures in story order (tree -> mixed copies -> counts), each in its own scroll box */
:root{--bg:#F6F8FB;--card:#FFFFFF;--fg:#18222F;--muted:#586578;--line:#D3DAE4;--grid:#E4E9F0;
--hp1:#2C5F9E;--hp1a:#8FB3E0;--hp2:#D9772B;--hp2a:#F2B880;--snv:#D23A2E;
--ca:#18222F;--ca-t:#FFFFFF;--cb:#2F8457;--cc:#7A58A8;--cd:#BF4688;--t-hp1:#2C5F9E;--t-hp2:#B45E1B;
--ok:#2E6F66;--ok2:#84B9AF;--bad:#C3CAD4;--t-ok:#2E6F66;--c1:#2EA57F;--c2:#8456C4;--c3:#D8A31E;--l2:#8A9A91;--t-c3:#9A7208;
--sans:"Noto Sans TC","PingFang TC","Microsoft JhengHei",system-ui,sans-serif;--mono:ui-monospace,"SFMono-Regular",Menlo,Consolas,monospace}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#10151C;--card:#18202A;--fg:#E7ECF2;--muted:#9BA8B8;--line:#303A47;--grid:#252E3A;
--ca:#E7ECF2;--ca-t:#10151C;--cb:#5DB887;--cc:#B091DC;--cd:#E58ABB;--t-hp1:#8FB3E0;--t-hp2:#F2B880;--ok:#3F8E83;--ok2:#9CCDC3;--bad:#4A5563;--t-ok:#84C7BB;--t-c3:#E3B64A;color-scheme:dark}}
:root[data-theme="dark"]{--bg:#10151C;--card:#18202A;--fg:#E7ECF2;--muted:#9BA8B8;--line:#303A47;--grid:#252E3A;
--ca:#E7ECF2;--ca-t:#10151C;--cb:#5DB887;--cc:#B091DC;--cd:#E58ABB;--t-hp1:#8FB3E0;--t-hp2:#F2B880;--ok:#3F8E83;--ok2:#9CCDC3;--bad:#4A5563;--t-ok:#84C7BB;--t-c3:#E3B64A;color-scheme:dark}
body{background:var(--bg);color:var(--fg);font-family:var(--sans);font-size:16px;line-height:1.7}
.wrap{max-width:1040px;margin:0 auto;padding-block:28px 56px;padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));display:flex;flex-direction:column;gap:28px}
h1{font-size:1.7rem;line-height:1.3;margin:0;text-wrap:balance}
h2{font-size:1.2rem;line-height:1.4;margin:0;text-wrap:balance}
p{margin:0;max-width:44em}
.lead{color:var(--muted)}
.cond{display:flex;flex-wrap:wrap;gap:8px;list-style:none;margin:0;padding:0}
.cond li{border:1px solid var(--line);background:var(--card);border-radius:999px;padding:2px 12px;font-size:.9rem}
section{display:flex;flex-direction:column;gap:12px;min-width:0}
.fig{background:var(--card);border:1px solid var(--line);border-radius:10px;overflow-x:auto;padding:12px}
.fig svg{display:block;width:100%;min-width:760px;height:auto;font-family:var(--sans)}
.legend{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:.9rem;color:var(--muted);margin:0;padding:0;list-style:none}
.legend li{display:flex;align-items:center;gap:6px}
.sw{display:inline-block;width:22px;height:10px;border-radius:5px}
.dot{display:inline-block;width:14px;height:14px;border-radius:50%}
.note{border-left:3px solid var(--line);padding-left:12px;color:var(--muted);font-size:.95rem}
.tw{overflow-x:auto;background:var(--card);border:1px solid var(--line);border-radius:10px}
table{border-collapse:collapse;font-family:var(--mono);font-size:.85rem;font-variant-numeric:tabular-nums;width:100%}
th,td{padding:6px 10px;text-align:right;border-bottom:1px solid var(--grid);white-space:nowrap}
th{color:var(--muted);font-weight:600}
th:nth-child(-n+3),td:nth-child(-n+3){text-align:left}
tbody tr:last-child td{border-bottom:0}
details{font-size:.95rem}
summary{cursor:pointer;font-weight:600}
summary:focus-visible{outline:2px solid var(--hp1);outline-offset:3px}
details ul{margin:8px 0 0;padding-left:1.2em;color:var(--muted)}
details li{margin:4px 0;max-width:46em}
a{color:var(--t-hp1)}
svg text{fill:var(--fg);font-size:14px}
svg .b{font-weight:700} svg .n{font-weight:400}
svg .small{font-size:12px} svg .tiny{font-size:10.5px}
svg .muted{fill:var(--muted)}
svg .num{font-variant-numeric:tabular-nums}
svg .hp1{fill:var(--hp1)} svg .hp1a{fill:var(--hp1a)} svg .hp2{fill:var(--hp2)} svg .hp2a{fill:var(--hp2a)}
svg .t-hp1{fill:var(--t-hp1)} svg .t-hp2{fill:var(--t-hp2)}
svg .snv{fill:var(--snv);stroke:#fff;stroke-width:.8}
svg .ref{fill:#fff;stroke:rgba(0,0,0,.35);stroke-width:1}
svg .chipt{fill:#fff;font-size:11.5px;font-weight:700}
svg .on-dark{fill:#fff} svg .on-light{fill:#18222F}
svg .seg{stroke:var(--card);stroke-width:1}
svg .edge{stroke:var(--fg);stroke-width:2;fill:none} svg .arrow{fill:var(--fg)}
svg .attach{stroke:var(--muted);stroke-width:1.5;stroke-dasharray:3 4;fill:none}
svg .grid{stroke:var(--grid);stroke-width:1} svg .rule{stroke:var(--muted);stroke-width:1.5}
svg .cell{fill:var(--bg);stroke:var(--muted);stroke-width:1.5}
svg .normal{fill:none;stroke:var(--muted);stroke-width:1.5;stroke-dasharray:4 3}
svg .ca{fill:var(--ca)} svg .cb{fill:var(--cb)} svg .cc{fill:var(--cc)} svg .cd{fill:var(--cd)}
svg .cat{fill:var(--ca-t)} svg .cbt{fill:#fff} svg .cct{fill:#fff} svg .cdt{fill:#fff}
svg .t-ca{fill:var(--ca)} svg .t-cb{fill:var(--cb)} svg .t-cc{fill:var(--cc)} svg .t-cd{fill:var(--cd)}
svg .nodet{font-size:17px;font-weight:700}
svg .big{font-size:16px}
svg .s-l2{stroke:var(--l2)} svg .s-c1{stroke:var(--c1)} svg .s-c2{stroke:var(--c2)} svg .s-c3{stroke:var(--c3)}
svg [class^='s-']{stroke-width:3;stroke-linecap:round}
svg .f-l2{fill:var(--l2)} svg .f-c1{fill:var(--c1)} svg .f-c2{fill:var(--c2)} svg .f-c3{fill:var(--c3)}
svg .t-l2{fill:var(--muted)} svg .t-c1{fill:var(--c1)} svg .t-c2{fill:var(--c2)} svg .t-c3{fill:var(--t-c3)}
svg .tint{fill-opacity:.18} svg .grp{fill:none;stroke:var(--muted);stroke-width:1.8} svg .grp.dash{stroke-dasharray:4 3}
svg .tube{fill:none;stroke:var(--muted);stroke-width:1.5} svg .tubeliq{fill:var(--line)}
svg .thin{stroke-width:1.6} svg .weak{stroke-dasharray:5 4;stroke:var(--muted)}
svg .hpn{fill:var(--muted)}
svg .ok1{fill:var(--ok)} svg .ok2{fill:var(--ok2)} svg .bad{fill:var(--bad)} svg .t-ok{fill:var(--t-ok)}
.yes{list-style:none;margin:0;padding:0;display:flex;flex-direction:column;gap:6px;max-width:46em}
.yes li{display:flex;gap:10px;align-items:baseline}
.yes b{flex:none;width:1.4em;text-align:center}
.yes .y{color:var(--t-ok)} .yes .m{color:var(--muted)}
"""

LEG_COMMON = ('<li><span class="sw" style="background:var(--hp1)"></span>HP1 那條染色體</li>'
              '<li><span class="sw" style="background:var(--hp2)"></span>HP2 那條染色體</li>'
              '<li><svg width="16" height="16" viewBox="0 0 16 16">' + star(8, 8, 7) + '</svg>somatic SNV（alt）</li>')

FIG4, _S, _EX = fig_hg008()
_COMP = int(_S['comparable_pairs'])

HTML = f"""<meta name="claude:viewport-fit-sides" content="cover">
<title>四細胞十 SNV 真值樹</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Noto+Sans+TC:wght@400;600;700&display=swap">
<style>{CSS}</style>
<div class="wrap">
<header style="display:flex;flex-direction:column;gap:12px">
<h1>最簡單的模擬真值樹，和它產生的 bulk 定序計數</h1>
<p class="lead">一棵指定好的樹、四顆取樣細胞、10 個 SNV。樹上每個 clone 各取一顆。每個 SNV 只發生一次，落在 HP1 或 HP2 其中一條，後代原樣繼承。</p>
<ul class="cond"><li>4 顆腫瘤細胞，各佔 1/4</li><li>purity 1.0</li><li>沒有 CNA、沒有突變遺失</li><li>每個位置深度 60</li><li>10 個 SNV</li></ul>
</header>

<section>
<h2>1　真值樹：每個 SNV 是哪個 clone 群的突變、落在哪條 HP</h2>
<p>箭頭從祖先指向後代。箭頭旁的標籤是箭頭所指那個 clone 群新增的突變，分 HP1、HP2 兩列。取樣細胞用虛線接到基因型相同的節點；細胞裡的兩條橫條是兩條同源染色體。</p>
<div class="fig">{fig_tree()}</div>
<ul class="legend">{LEG_COMMON}
<li><span class="dot" style="background:var(--ca)"></span><span class="dot" style="background:var(--cb)"></span><span class="dot" style="background:var(--cc)"></span><span class="dot" style="background:var(--cd)"></span>clone A、B、C、D</li></ul>
<p class="note">CCF 是「帶這個節點突變的細胞比例」，包含後代。所以 A 是 100%，不是 1/4。細胞 ②、③、④ 都帶 B 的突變，所以 B 是 75%。</p>
</section>

<section>
<h2>2　混成一管：樣本裡有 8 條染色體 copy</h2>
<p>四顆細胞各有一條 HP1、一條 HP2。混合後，每個 SNV 位置有 8 條 copy。星號是帶 alt 的 copy，白點是 ref。</p>
<div class="fig">{fig_mix()}</div>
<ul class="legend">{LEG_COMMON}
<li><svg width="14" height="14" viewBox="0 0 14 14"><circle class="ref" cx="7" cy="7" r="3.6"/></svg>ref</li></ul>
<p class="note">每個 SNV 的 alt 只出現在一種顏色的橫條上。這就是「HP 歸屬」：定序後它仍留在計數裡。「哪幾顆細胞帶這個 SNV」則在混合後消失。</p>
</section>

<section>
<h2>3　模擬的 bulk 資料：每個 SNV 的四個 HP 計數</h2>
<p>深度 60 平均分給 8 條 copy，每條 7.5 條 read。所以每個帶 alt 的 copy 貢獻 7.5 條 alt read。下圖是期望值，所以會出現小數。</p>
<div class="fig">{fig_counts()}</div>
<ul class="legend">
<li><span class="sw" style="background:var(--hp1)"></span>HP1_REF</li>
<li><span class="sw" style="background:var(--hp1a)"></span>HP1_ALT</li>
<li><span class="sw" style="background:var(--hp2)"></span>HP2_REF</li>
<li><span class="sw" style="background:var(--hp2a)"></span>HP2_ALT</li></ul>
<p class="note">S7 和 S8 的 alt 合計都是 7.5，VAF 相同；四個欄位能分出 S7 在 HP1、S8 在 HP2。</p>
<div class="tw">{table()}</div>
<p class="note">這些是期望值，不是 diplosim 的輸出。diplosim 實際抽樣時，深度是 Poisson、alt 數是 Binomial、ref 在兩條 HP 之間也用 Binomial 分配，所以每次的數字會在期望值附近波動。欄位名稱沿用 <code>diplosim.tsv</code>。</p>
</section>

<section>
<h2>4　對照真實資料：HG008 的 clone 也是這樣繼承的</h2>
<p>模擬樹假設：SNV 發生時落在一條 HP，後代原樣帶著它。HG008 的 8 株 clone 可以直接檢查這件事。每一株的 HP 編號各自獨立，所以比的是「兩個主幹 SNV 在同一條，還是不同條」；這個關係在每一株都應該相同。左邊的樹是用 8 株重建的參考樹，畫法和 11-18 週報相同；它是推論，不是真值。</p>
<div class="fig">{FIG4}</div>
<ul class="legend"><li><span class="sw" style="background:var(--hp1)"></span>HP1</li><li><span class="sw" style="background:var(--hp2)"></span>HP2</li>
<li><svg width="16" height="16" viewBox="0 0 16 16">{star(8, 8, 7)}</svg>SNV</li></ul>
<ul class="yes">
<li><b class="y">✓</b><span>後代帶著祖先的 SNV，而且還在同一條染色體上：HG008 有實測（{int(_S['consistent']):,}／{_COMP:,} 對，{int(_S['consistent']) / _COMP * 100:.1f}%，8 株互不相關時的隨機值約 {float(_S['chance_frac']) * 100:.1f}%）。</span></li>
<li><b class="y">✓</b><span>同一顆細胞的不同 SNV 可以落在不同條：HG008 有 {int(_S['consistent_trans']):,} 對主幹 SNV 是這樣。</span></li>
<li><b class="m">—</b><span>樹的形狀、4 顆細胞各佔 1/4、10 個 SNV、哪個 SNV 在哪條 HP：是這個例子自己設定的，HG008 沒有驗證這些。</span></li>
</ul>
<p class="note">SNV1 是 {_EX['chrom']}:{_EX['pos'][0]:,}，SNV2 是 {_EX['chrom']}:{_EX['pos'][1]:,}。HG008 的 HP1、HP2 是 GIAB 組裝的 hap1、hap2。每一株的方向是用同一個定相區塊裡另外 {_EX['anchors']} 個主幹 SNV 定的，沒有用到 SNV1、SNV2 自己的標籤；8 株都得到 SNV1 在 HP1、SNV2 在 HP2，和 GIAB benchmark 對這兩個 SNV 的標籤相同。哪條是父源或母源仍然不知道。HG008 是一個癌細胞株的 8 株 clone，不是病人腫瘤。不一致的 {int(_S['discordant'])} 對集中在距離遠和 LOH 的區段，型態像定相誤差，但不能排除少數是真的事件。詳見 <code>lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/</code>。</p>
</section>

<details>
<summary>畫法參考了哪些來源</summary>
<ul>
<li>節點是 clone、箭頭從祖先指向直接後代：Pairtree（Wintersinger 2022，圖 1C）。</li>
<li>根是正常細胞，畫成空心：PhyloWGS（Deshwar 2015，圖 1）、SCITE（Jahn 2016，圖 1）。</li>
<li>突變標在箭頭旁：TRACERx（Frankell 2023）。PhyloWGS、Pairtree 寫在節點裡；兩種都有人用，這裡選標在箭頭旁。</li>
<li>取樣細胞接到基因型相同的節點：SCITE（Jahn 2016，圖 1f）。</li>
<li>每個 clone 一個顏色並標 CCF、祖先 clone 用黑色：Tarabichi 2021（圖 1a）。</li>
<li>兩條同源染色體畫成一對、各一個顏色：Porubsky 2016（圖 1A）。標籤寫 HP1／HP2，不寫父源／母源：Sakamoto 2022（圖 3e）、Akbari 2023。</li>
<li>HP 的顏色沒有跨論文的固定標準（Sakamoto 2022 用紅、藍；MEDICC2 用橘、藍）。這裡沿用本研究簡報的固定配色：HP1 藍、HP2 橘。</li>
<li>純二倍體時 VAF 是 CCF 的一半：Tarabichi 2021（Box 1）、Dentro 2017（圖 2）。</li>
<li>在查過的來源裡，沒找到「四個 HP 計數」的固定畫法，也沒找到 SNV 在染色體示意圖上的固定記號。這兩項是這裡自己定的。</li>
<li>以上引文由 AI subagent 讀圖說文字整理，沒有看過原圖，也還沒逐條回原文核對。</li>
</ul>
</details>
</div>
"""

if __name__ == '__main__':
    out = Path(__file__).with_name('index.html')
    out.write_text(HTML, encoding='utf-8')
    print(out, len(HTML))
