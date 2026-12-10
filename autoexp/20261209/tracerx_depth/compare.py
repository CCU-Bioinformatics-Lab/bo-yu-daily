"""TRACERx 真實樹 vs 作者模擬樹 vs diplosim 樹：最大深度、葉子數、多叉，依腫瘤 clone 數分層。

定義（三組一樣）：只看腫瘤 clone（正常根去掉）；n = 腫瘤 clone 數（含主幹）；
最大深度 = 主幹到最深葉子的邊數；葉子 = 沒有子節點的 clone；多叉 = 某節點子節點 ≥ 3。
- 真實：derived_tsv/tree_edges.tsv（= rds 的 graph_pyclone$Corrected_tree），沒有正常根，主幹 = tree_meta.trunk。
- 作者模擬：Truncal == Yes 那條邊的 Parent 是正常根（去掉），Child 是主幹。
- diplosim：同上（diplosim_treeedges.tsv 的 Truncal == Yes 邊）。

比較：兩組 n 分布不同時，用第一組在共同 n 上的分布當目標，對兩組各自加權（w = 目標(n)／該組 n 的樹數），
算加權直方圖的 TVD；置換檢定在每個 n 內打散組別（保留各 n 的組大小），2000 次（向量化）。\n每層 diplosim 抽 300 棵、n 分布照真實（diplosim）；有作者模擬的層另抽 300 棵照作者 n 分布（diplosim_a），兩組不重疊。

用法：python3 compare.py  （輸出 work/per_tree.tsv、results.tsv、contract.tsv）
"""
import glob
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "work")
TX = "/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/"
NPERM = 2000
RNG = np.random.default_rng(20261209)
STRATA = [("5", 5, 5), ("6-8", 6, 8), ("9-15", 9, 15), ("16-30", 16, 30)]


def shape(edges, trunk):
    """edges: list of (parent, child) among tumour clones only."""
    kids = defaultdict(list)
    nodes = {trunk}
    for p, c in edges:
        if p == c:  # 真實表裡只有主幹的腫瘤記成自環（1→1），跳過
            continue
        kids[p].append(c)
        nodes.update((p, c))
    depth, stack = 0, [(trunk, 0)]
    seen = 0
    while stack:
        v, d = stack.pop()
        seen += 1
        assert seen <= len(nodes), "cycle"
        depth = max(depth, d)
        stack.extend((c, d + 1) for c in kids[v])
    assert seen == len(nodes), "tree not connected from trunk"
    leaves = sum(1 for v in nodes if not kids[v])
    maxk = max((len(k) for k in kids.values()), default=0)
    return len(nodes), depth, leaves, maxk


def from_table(df):
    tr = df[df.Truncal == "Yes"]
    assert len(tr) == 1
    root, trunk = int(tr.Parent.iloc[0]), int(tr.Child.iloc[0])
    edges = [(int(p), int(c)) for p, c in zip(df.Parent, df.Child) if p != root]
    return edges, trunk


def load():
    rows = []
    e = pd.read_csv(TX + "derived_tsv/tree_edges.tsv", sep="\t", dtype=str)
    meta = pd.read_csv(TX + "derived_tsv/tree_meta.tsv", sep="\t", dtype=str).set_index("tumour_id")
    for tid, g in e.groupby("tumour_id"):
        n, d, l, k = shape(list(zip(g.parent, g.child)), meta.loc[tid, "trunk"])
        rows.append(("real", tid, n, d, l, k))
    a = pd.read_csv(TX + "extracted/figurecode/data/20221109_TRACERx421_simulated_trees.table.tsv", sep="\t")
    for tid, g in a.groupby("tumour_id"):
        rows.append(("author", tid) + shape(*from_table(g)))
    for f in sorted(glob.glob(os.path.join(W, "trees", "*.tsv"))):
        g = pd.read_csv(f, sep="\t")
        nid = os.path.basename(f)[:-4]
        r = shape(*from_table(g))
        assert r[0] == int(nid.split("_")[0][1:])
        rows.append(("diplosim", nid) + r)
    return pd.DataFrame(rows, columns=["group", "id", "n", "depth", "leaves", "maxk"])


def compare(A, B, col, binary=False):
    """A is the reference: its n distribution (on common n) is the target.
    Within-n permutation keeps each group's count per n, so per-(n, group) weights stay fixed; vectorized."""
    common = sorted(set(A.n) & set(B.n))
    A, B = A[A.n.isin(common)], B[B.n.isin(common)]
    target = A.n.value_counts(normalize=True)
    cA, cB = A.n.value_counts(), B.n.value_counts()
    x = np.concatenate([A[col].values, B[col].values])
    if binary:
        x = (x >= 3).astype(int)
    n = np.concatenate([A.n.values, B.n.values])
    lab = np.r_[np.zeros(len(A), bool), np.ones(len(B), bool)]
    cats = np.unique(x)
    X = (x[:, None] == cats[None, :]).astype(float)          # N x C
    wA = np.array([target[v] / cA[v] for v in n])
    wB = np.array([target[v] / cB[v] for v in n])
    L = np.empty((NPERM + 1, len(n)), bool)
    L[0] = lab
    for v in common:
        ii = np.where(n == v)[0]
        L[1:, ii] = RNG.permuted(np.broadcast_to(lab[ii], (NPERM, len(ii))), axis=1)
    hA = ((~L) * wA) @ X
    hB = (L * wB) @ X
    t = 0.5 * np.abs(hA - hB).sum(1)
    obs = t[0]
    ge = int((t[1:] >= obs - 1e-12).sum())
    dist = lambda hh: "/".join(f"{c}:{p:.2f}" for c, p in zip(cats, hh) if p > 0.005)
    return dict(nA=len(A), nB=len(B), n_common=f"{common[0]}-{common[-1]}", tvd=round(obs, 3),
                p=round((ge + 1) / (NPERM + 1), 4), distA=dist(hA[0]), distB=dist(hB[0]))


def draw_matched(pool, ref, size, used):
    """Draw `size` diplosim trees whose n distribution follows ref's (largest-remainder), skipping used ids."""
    frac = ref.n.value_counts(normalize=True) * size
    k = np.floor(frac).astype(int)
    for v in (frac - k).sort_values(ascending=False).index[: size - k.sum()]:
        k[v] += 1
    out = []
    for v, m in k.items():
        cand = pool[(pool.n == v) & ~pool.id.isin(used)]
        out.append(cand.sample(min(m, len(cand)), random_state=int(RNG.integers(1 << 31))))
    d = pd.concat(out)
    used.update(d.id)
    return d


def summarize(df):
    out = []
    for g, d in df.groupby("group"):
        out.append(dict(group=g, trees=len(d), n=f"{d.n.min()}-{d.n.max()}", mean_depth=round(d.depth.mean(), 2),
                        depth_le3=round((d.depth <= 3).mean(), 2), mean_leaves=round(d.leaves.mean(), 2),
                        poly=round((d.maxk >= 3).mean(), 2)))
    return out


def contract(edges, trunk, snvs, k):
    """Observed tree after merging every non-trunk clone whose own edge has < k SNVs into its parent."""
    parent = {c: p for p, c in edges}
    alive = lambda v: v == trunk or snvs[v] >= k

    def up(v):
        p = parent[v]
        while not alive(p):
            p = parent[p]
        return p
    return [(up(c), c) for p, c in edges if alive(c)]


def main():
    df = load()
    df.to_csv(os.path.join(W, "per_tree.tsv"), sep="\t", index=False)
    res = []
    for name, lo, hi in STRATA:
        s = df[(df.n >= lo) & (df.n <= hi)]
        grp = {g: s[s.group == g] for g in ("real", "author")}
        used = set()
        pool = s[s.group == "diplosim"]
        grp["diplosim"] = draw_matched(pool, grp["real"], 300, used).assign(group="diplosim")
        if len(grp["author"]):
            grp["diplosim_a"] = draw_matched(pool, grp["author"], 300, used).assign(group="diplosim_a")
        for g, d in grp.items():
            for r in summarize(d):
                res.append(dict(stratum=name, kind="summary", **r))
        pairs = [("real", "diplosim"), ("real", "author"), ("author", "diplosim_a")]
        for a, b in pairs:
            if a not in grp or b not in grp or len(grp[a]) == 0 or len(grp[b]) == 0 or not set(grp[a].n) & set(grp[b].n):
                continue
            for col, binr in (("depth", False), ("leaves", False), ("maxk", True)):
                r = compare(grp[a], grp[b], col, binr)
                res.append(dict(stratum=name, kind=f"{a}_vs_{b}", metric="poly" if binr else col, **r))
    pd.DataFrame(res).to_csv(os.path.join(HERE, "results.tsv"), sep="\t", index=False)

    # (3) 偵測下限試算：作者模擬真值樹，SNV < k 的 clone 併入親代，再依觀測 n 分層比真實
    a = pd.read_csv(TX + "extracted/figurecode/data/20221109_TRACERx421_simulated_trees.table.tsv", sep="\t")
    real = df[df.group == "real"]
    crow = []
    for k in (5, 10, 20, 40):
        obs = []
        for tid, g in a.groupby("tumour_id"):
            edges, trunk = from_table(g)
            snvs = dict(zip(g.Child.astype(int), g.SNVs))
            ce = contract(edges, trunk, snvs, k)
            obs.append(("author_k%d" % k, tid) + shape(ce, trunk))
        o = pd.DataFrame(obs, columns=df.columns)
        for name, lo, hi in STRATA:
            s, rs = o[(o.n >= lo) & (o.n <= hi)], real[(real.n >= lo) & (real.n <= hi)]
            if len(s) < 10 or not set(s.n) & set(rs.n):
                continue
            r = compare(rs, s, "depth")
            rp = compare(rs, s, "maxk", True)
            crow.append(dict(k=k, stratum=name, trees=len(s), mean_depth=round(s.depth.mean(), 2),
                             real_mean_depth=round(rs[rs.n.isin(s.n)].depth.mean(), 2),
                             poly=round((s.maxk >= 3).mean(), 2), tvd_depth=r["tvd"], p_depth=r["p"],
                             tvd_poly=rp["tvd"], p_poly=rp["p"]))
    pd.DataFrame(crow).to_csv(os.path.join(HERE, "contract.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    sys.exit(main())
