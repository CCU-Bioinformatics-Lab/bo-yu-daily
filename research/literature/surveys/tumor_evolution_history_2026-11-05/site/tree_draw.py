"""A small top-down clone tree for one cancer type: the normal cell on top, branches below.

Every edge carries an evidence tag, so the reader sees how each step is known.
Dashed nodes and edges mean "the paper gives no detail here"; nothing else is drawn without a source.
"""
from lib import S, width

EVIDENCE = {"直": "同病人前驅病灶和腫瘤直接比較", "樹": "單一腫瘤的多區域或單細胞樹", "排": "跨病人排序（族群平均）",
            "鐘": "分子時鐘推估", "模": "數學模型", "縱": "治療前後的縱向取樣"}


def layout(nodes):
    """nodes: list of dicts with id, parent. Returns {id: (depth, y-slot)}; leaves get even slots."""
    kids = {}
    for n in nodes:
        kids.setdefault(n["parent"], []).append(n["id"])
    pos, slot = {}, [0]
    def walk(i, d):
        ch = kids.get(i, [])
        if not ch:
            pos[i] = (d, slot[0]); slot[0] += 1
            return pos[i][1]
        ys = [walk(c, d + 1) for c in ch]
        pos[i] = (d, sum(ys) / len(ys))
        return pos[i][1]
    walk(nodes[0]["id"], 0)
    return pos, slot[0]


def cancer_tree(name, nodes, mode, hap):
    """A top-down tree: the normal cell at the top, time runs downward; each label sits right of its node.
    nodes[0] is the root. Each node: id, parent, label, sub, ev (edge evidence), dashed, fill, time."""
    pos, n_leaves = layout(nodes)
    depth = max(d for d, _ in pos.values())
    rowh, top = 76, 36
    spacing = min(260, 530 / max(n_leaves - 1, 1))
    left = max(40, (800 - spacing * (n_leaves - 1) - 230) / 2)
    X = lambda slot: left + slot * spacing
    Y = lambda d: top + d * rowh + 16
    by = {n["id"]: n for n in nodes}
    s = S(name, 800, Y(depth) + 120)
    for n in nodes[1:]:
        p = by[n["parent"]]
        (d0, x0), (d1, x1) = pos[p["id"]], pos[n["id"]]
        xa, xb, ya, yb = X(x0), X(x1), Y(d0), Y(d1)
        s.path(f"M{xa:.1f} {ya + 16:.1f} C {xa:.1f} {ya + 44:.1f}, {xb:.1f} {yb - 44:.1f}, {xb:.1f} {yb - 16:.1f}",
               "line2", 3, dash=n.get("dashed", False))
        mx, my = (xa + xb) / 2, (ya + yb) / 2
        if n.get("ev"):
            s.rect(mx - 11, my - 11, 22, 22, "paper", "ink2", r=4, sw=1.2)
            s.text(mx, my + 5, n["ev"], "s", "middle")
        if n.get("time"):
            w = width(n["time"], 12.5) + 20
            cx = mx - 16 - w if xb < xa else mx + 16
            s.rect(cx, my - 10, w, 20, "hl", r=10)
            s.text(cx + 10, my + 4, n["time"], "s")
    for n in nodes:
        d, slot = pos[n["id"]]
        x, y = X(slot), Y(d)
        if n.get("dashed"):
            s.circle(x, y, 15, "panel2", "ink2", 1.5, dash=True)
        else:
            s.cell(x, y, 15, n.get("fill", "normal" if d == 0 else "c1"), ["mut"] * min(d, 3))
        s.text(x + 24, y - 1, n["label"], "b")
        if n.get("sub"):
            s.text(x + 24, y + 17, n["sub"], "s")
    yb = Y(depth) + 46
    used = []
    for n in nodes[1:]:
        if n.get("ev") and n["ev"] not in used:
            used.append(n["ev"])
    x = 30
    for e in used:
        s.rect(x, yb - 13, 20, 20, "paper", "ink2", r=4, sw=1.2); s.text(x + 10, yb + 2, e, "s", "middle")
        s.text(x + 26, yb + 2, EVIDENCE[e], "s")
        x += 36 + width(EVIDENCE[e], 12.5) + 14
    s.rect(20, yb + 20, 370, 36, "panel", r=8)
    s.text(36, yb + 43, "演化模式", "s"); s.text(110, yb + 43, mode, "b")
    s.rect(410, yb + 20, 370, 36, "panel", r=8)
    s.text(426, yb + 43, "爸媽兩條", "s"); s.text(500, yb + 43, hap, "b")
    return s
