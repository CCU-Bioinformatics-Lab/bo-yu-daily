"""解釋 (3)：真實 5 clone 樹是較大真樹經偵測／合併後剩下的？（規則事先寫定，不調）

diplosim 樹 n = 6..15 各 300 棵（gen_detect.sh；--n-snv 1000）。兩種規則各套一次：
(a) 非主幹 clone 自己那條邊 SNV < 5 → 併入親代（子 clone 接到親代）。
(b) CCF < 0.05 → 移除，子 clone 接到親代。
(c) 反覆把「和親代 CCF 差 < 0.1」或「SNV < 5」的 clone 併入親代（見 merge_close）。CCF = 子樹內 clone 比例總和 ÷ purity（cloneprops，正常細胞除外）。
只留偵測後剛好 5 個 clone 的樹，和真實 n = 5 的 30 棵比最大深度、多叉（定義與 compare.py 相同）。

用法：python3 detect.py  （寫 detect.tsv、detect_origin.tsv、work/detect_per_tree.tsv）
"""
import glob
import os

import pandas as pd

import compare as C

SKIP = {"n14_s1450228"}  # diplosim 該 seed 失敗（duplicate CHR/POS），檔案是上一個 seed 的殘留


def subtree_ccf(edges, trunk, props, purity):
    kids = {}
    for p, c in edges:
        kids.setdefault(p, []).append(c)
    ccf = {}

    def rec(v):
        s = props.get(v, 0.0) + sum(rec(c) for c in kids.get(v, []))
        ccf[v] = s / purity
        return s
    rec(trunk)
    return ccf


def collapse(edges, trunk, keep):
    """Drop nodes where keep(v) is False (never the trunk); their children attach to the nearest kept ancestor."""
    parent = {c: p for p, c in edges}

    def up(v):
        p = parent[v]
        while p != trunk and not keep(p):
            p = parent[p]
        return p
    return [(up(c), c) for p, c in edges if c != trunk and keep(c)]


def merge_close(edges, trunk, ccf, snvs, dccf=0.1, min_snv=5):
    """(c) 反覆併：非主幹 clone 若和目前親代 CCF 差 < dccf 或 SNV < min_snv，併入親代（SNV 加到親代，子 clone 接親代）。
    每輪併 CCF 差最小的一個（同差時 SNV 少的先），直到沒有可併的。CCF 用原樹子樹 CCF（併入親代不改變親代的子樹 CCF）。"""
    parent = {c: p for p, c in edges}
    snv = dict(snvs)
    while True:
        cand = [(ccf[parent[v]] - ccf[v], snv[v], v) for v in parent
                if ccf[parent[v]] - ccf[v] < dccf or snv[v] < min_snv]
        if not cand:
            break
        _, _, v = min(cand)
        p = parent.pop(v)
        snv[p] = snv.get(p, 0) + snv.pop(v)
        for c in parent:
            if parent[c] == v:
                parent[c] = p
    return [(p, c) for c, p in parent.items()]


def main():
    rows = []
    for f in sorted(glob.glob(os.path.join(C.W, "detect", "*.edges.tsv"))):
        tid = os.path.basename(f)[: -len(".edges.tsv")]
        if tid in SKIP:
            continue
        g = pd.read_csv(f, sep="\t")
        pr = pd.read_csv(f.replace(".edges.tsv", ".props.tsv"), sep="\t")
        edges, trunk = C.from_table(g)
        n0 = C.shape(edges, trunk)[0]
        assert n0 == int(tid.split("_")[0][1:])
        snvs = dict(zip(g.Child.astype(int), g.SNVs))
        tum = pr[pr.Is_Normal == "No"]
        props = dict(zip(tum.Clone.astype(int), tum.Proportion))
        purity = tum.Proportion.sum()
        ccf = subtree_ccf(edges, trunk, props, purity)
        for rule, keep in (("a_snv_lt5", lambda v: snvs[v] >= 5), ("b_ccf_lt0.05", lambda v: ccf[v] >= 0.05)):
            n, d, l, k = C.shape(collapse(edges, trunk, keep), trunk)
            rows.append(dict(rule=rule, id=tid, n0=n0, n=n, depth=d, leaves=l, maxk=k))
        n, d, l, k = C.shape(merge_close(edges, trunk, ccf, snvs), trunk)
        rows.append(dict(rule="c_dccf_lt0.1_or_snv_lt5", id=tid, n0=n0, n=n, depth=d, leaves=l, maxk=k))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(C.W, "detect_per_tree.tsv"), sep="\t", index=False)

    real = pd.read_csv(os.path.join(C.W, "per_tree.tsv"), sep="\t")
    real = real[(real.group == "real") & (real.n == 5)]
    out, orig = [], []
    for rule, d in df.groupby("rule"):
        s = d[d.n == 5]
        dep = C.compare(real, s, "depth")
        pol = C.compare(real, s, "maxk", True)
        out.append(dict(rule=rule, trees_in=len(d), trees_n5=len(s), tvd_depth=dep["tvd"], p_depth=dep["p"],
                        depth_real=dep["distA"], depth_sim=dep["distB"], poly_real=round((real.maxk >= 3).mean(), 2),
                        poly_sim=round((s.maxk >= 3).mean(), 2), tvd_poly=pol["tvd"], p_poly=pol["p"]))
        for n0, c in s.n0.value_counts().sort_index().items():
            orig.append(dict(rule=rule, n0=n0, trees_n5=c, frac_of_n0=round(c / (d.n0 == n0).sum(), 3)))
    pd.DataFrame(out).to_csv(os.path.join(C.HERE, "detect.tsv"), sep="\t", index=False)
    pd.DataFrame(orig).to_csv(os.path.join(C.HERE, "detect_origin.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
