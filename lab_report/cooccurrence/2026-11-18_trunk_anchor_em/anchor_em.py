"""Label-free: read co-occurrence anchors + binomial mixture with a fixed trunk component (README §3).

python3 anchor_em.py /bip8_disk/boyu114/trunk_adj_cooccur_2026-11-18 > summary.txt   (writes per_clone.tsv)
numpy lives in the user site, so this runs without -I (like ../../haploclone_reconstruction/2026-11-15_close_ccf_oracle/group_level.py).
"""
import csv
import math
import statistics as st
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT, HERE = Path(sys.argv[1]), Path(__file__).resolve().parent
TOL, ERR, N_RAND, KMAX_EXTRA = 0.05, 1e-3, 20, 3
exec(open(HERE.parent / "2026-11-18_group_level_by_gap/_shared.py").read())   # match() etc.


def read(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def em(k, n, t, free_init, anchor, iters=300):
    """Components: trunk (CCF 1, column 0) + free ones. Anchors get no trunk responsibility."""
    f = np.concatenate([[1.0], free_init])
    K = len(f)
    w = np.full(K, 1 / K)
    lc = np.array([math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1) for a, b in zip(n, k)])
    prev = -np.inf
    for _ in range(iters):
        p = np.clip(t * f[None, :], ERR, 1 - ERR)
        ll = lc[:, None] + k[:, None] * np.log(p) + (n - k)[:, None] * np.log1p(-p) + np.log(w + 1e-300)[None, :]
        ll[anchor, 0] = -np.inf
        mx = ll.max(1, keepdims=True)
        tot = mx[:, 0] + np.log(np.exp(ll - mx).sum(1))
        cur = tot.sum()
        r = np.exp(ll - tot[:, None])
        w = r.mean(0)
        num, den = (r * k[:, None]).sum(0), (r * (n * t)[:, None]).sum(0)
        f[1:] = np.clip(np.where(den[1:] > 0, num[1:] / np.maximum(den[1:], 1e-300), f[1:]), 0.0, 1.0)
        if cur - prev < 1e-6:
            break
        prev = cur
    return cur, f, r.argmax(1)


def fit(k, n, t, anchor, K, rng):
    if K == 1:
        if anchor.any():   # anchors cannot sit in the trunk-only model
            return -np.inf, np.array([1.0]), np.zeros(len(k), int)
        return em(k, n, t, np.array([]), anchor)
    return max((em(k, n, t, np.sort(rng.uniform(0.02, 1.0, K - 1)), anchor) for _ in range(N_RAND)),
               key=lambda x: x[0])


def one(s):
    rng = np.random.default_rng(s)
    W = ROOT / f"in{s}"
    tt = read(W / "truth_tree.tsv")
    par = {r["clone"]: r["parent"] for r in tt}
    tccf = {r["clone"]: float(r["true_ccf"]) for r in tt}
    T = next(c for c in par if par[c] == "root")
    truth = {r["mutation_id"]: r["clone"] for r in read(W / "truth.tsv")}
    ids, ks, ns, t = [], [], [], None
    for r in read(W / "data_hp.tsv"):
        t = float(r["tumour_content"])
        h = "1" if r["snv_hp"] == "HP1" else "2"
        ids.append(r["mutation_id"]); ks.append(int(r[f"alt_hp{h}"])); ns.append(int(r[f"ref_hp{h}"]) + int(r[f"alt_hp{h}"]))
    is_anchor = set()
    for r in read(W / "pairs.tsv"):
        if int(r["n01"]) >= 1:
            is_anchor.add(r["mutation_i"])
        if int(r["n10"]) >= 1:
            is_anchor.add(r["mutation_j"])
    k, n = np.array(ks, float), np.array(ns, float)
    anc_mask = np.array([m in is_anchor for m in ids])
    none_mask = np.zeros(len(ids), bool)
    Ktrue = len(tccf)
    found, fits_by = {}, {}
    for ver, mask in (("anchor", anc_mask), ("noanchor", none_mask)):
        fits = {K: fit(k, n, t, mask, K, rng) for K in range(1, Ktrue + KMAX_EXTRA + 1)}
        fits_by[ver] = fits
        bic = {K: -2 * fits[K][0] + (2 * K - 2) * math.log(len(k)) for K in fits}
        for sel, K in (("bic", min(bic, key=bic.get)), ("knownK", Ktrue)):
            est = {str(i): v for i, v in enumerate(fits[K][1])}
            mp = match(tccf, est)
            found[ver, sel] = ({c for c, r in mp.items() if abs(tccf[c] - est[r]) <= TOL}, K, mp, fits[K][2])
    trow = dict(tree=s, has_adjacent=int(any(par[c] == T and 1 - tccf[c] < 0.1 for c in tccf if c != T)))
    for (ver, sel), (fs, K, mp, lab) in found.items():
        fv = fits_by[ver][K][1]
        near = [j for j in range(1, len(fv)) if 0.9 <= fv[j] < 1.0 and (lab == j).sum() > 0]
        trow[f"{ver}_{sel}_ccfs"] = ",".join(f"{x:.3f}" for x in fv)
        trow[f"{ver}_{sel}_near"] = int(bool(near))
        # composition of near-trunk components (added after the first run): share of their SNVs that are truly trunk
        nn = [i for i in range(len(ids)) if lab[i] in near]
        trow[f"{ver}_{sel}_near_trunkshare"] = round(sum(truth[ids[i]] == T for i in nn) / len(nn), 3) if nn else ""
    rows = [trow]
    for c in tccf:
        if c == T:
            continue
        mem = [m for m in truth if truth[m] == c]
        row = dict(tree=s, clone=c, ccf=tccf[c], adjacent=int(par[c] == T and 1 - tccf[c] < 0.1),
                   n_snv=len(mem), share=round(len(mem) / len(truth), 4),
                   anchor_frac=round(sum(m in is_anchor for m in mem) / len(mem), 4),
                   trunk_false_anchors=sum(truth[m] == T for m in is_anchor))
        idx = [ids.index(m) for m in mem]
        for (ver, sel), (fs, K, mp, lab) in found.items():
            row[f"{ver}_{sel}_found"] = int(c in fs)
            row[f"{ver}_{sel}_sep"] = int(c in fs and T in fs)
            row[f"{ver}_{sel}_K"] = K
            # added after the first run (README §5): is the matched component really made of this clone's SNVs?
            j = int(mp[c]) if c in mp else -1
            inj = int(sum(lab[i] == j for i in idx))
            row[f"{ver}_{sel}_recall"] = round(inj / len(mem), 3)
            row[f"{ver}_{sel}_prec"] = round(inj / max(1, int((lab == j).sum())), 3)
        rows.append(row)
    return rows


if __name__ == "__main__":
    with Pool(16) as p:
        out = p.map(one, range(101, 401))
    trees_out = [rr[0] for rr in out]
    rows = [r for rr in out for r in rr[1:]]
    with open(HERE / "per_tree.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(trees_out[0]), delimiter="\t"); w.writeheader(); w.writerows(trees_out)
    with open(HERE / "per_clone.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    adj = [r for r in rows if r["adjacent"]]
    oth = [r for r in rows if not r["adjacent"]]
    print("300 trees, 60x, purity 0.9, 5.3 SNV/Mb, read 33 kb. Trunk component fixed at CCF 1.")
    print(f"trunk SNVs wrongly marked as anchors (all trees): {sum(r['trunk_false_anchors'] for r in {r['tree']: r for r in rows}.values())}")
    print(f"trunk-adjacent clones: {len(adj)}; share of their SNVs that are anchors: median {st.median(r['anchor_frac'] for r in adj):.3f}")

    def line(lab, g):
        if not g:
            return
        out = [f"{lab:<26} n={len(g):>4}"]
        for ver in ("anchor", "noanchor"):
            for sel in ("bic", "knownK"):
                sep = [r for r in g if r[f'{ver}_{sel}_sep']]
                real = sum(r[f'{ver}_{sel}_recall'] >= 0.5 and r[f'{ver}_{sel}_prec'] >= 0.5 for r in sep)
                out.append(f"{ver[:4]}-{sel}: sep {100*len(sep)/len(g):5.1f}% (real {100*real/len(g):5.1f}%)")
        print("  ".join(out))
    print("\nTrunk-adjacent clone and trunk both found (separated); real = also >= 50% of its SNVs in the matched component and >= 50% of that component is its SNVs:")
    line("all adjacent", adj)
    line("gap < 0.05", [r for r in adj if 1 - r["ccf"] < 0.05])
    line("gap 0.05-0.1", [r for r in adj if 1 - r["ccf"] >= 0.05])
    line("share < 5%", [r for r in adj if r["share"] < 0.05])
    line("share >= 5%", [r for r in adj if r["share"] >= 0.05])

    def line2(lab, g):
        out = [f"{lab:<26} n={len(g):>4}"]
        for ver in ("anchor", "noanchor"):
            for sel in ("bic", "knownK"):
                out.append(f"{ver[:4]}-{sel}: found {100*st.mean(r[f'{ver}_{sel}_found'] for r in g):5.1f}%")
        print("  ".join(out))
    print("\nOther non-trunk clones found (does the anchor rule hurt them?):")
    line2("other clones", oth)
    trees = {r["tree"]: r for r in rows}.values()
    print("\nControl (added after the first run): trees with a fitted component at CCF 0.9-1.0 (non-empty)")
    for ver in ("anchor", "noanchor"):
        for sel in ("bic", "knownK"):
            a = [t_ for t_ in trees_out if t_["has_adjacent"]]; b = [t_ for t_ in trees_out if not t_["has_adjacent"]]
            sh = [float(t_[f"{ver}_{sel}_near_trunkshare"]) for t_ in trees_out if t_[f"{ver}_{sel}_near_trunkshare"] != ""]
            print(f"  {ver:<8} {sel:<6}: with adjacent clone {sum(t_[f'{ver}_{sel}_near'] for t_ in a)}/{len(a)}"
                  f"  without {sum(t_[f'{ver}_{sel}_near'] for t_ in b)}/{len(b)}"
                  f"  median share of trunk SNVs inside those components {st.median(sh) if sh else float('nan'):.2f}")
    print("\nMean K chosen by BIC: anchor %.2f, no anchor %.2f (true 5)" % (
        st.mean(r["anchor_bic_K"] for r in trees), st.mean(r["noanchor_bic_K"] for r in trees)))
