#!/usr/bin/env python3
"""Liu 2020 (Nat Commun, 293 prostate tumours, single region): how much does the pipeline choice move
the number of subclones and the truncal (clonal) SNV fraction of the SAME tumour?

Re-analysis; rules fixed before looking at results:
  input: Supplementary Data 01-04, 09-20 = the 16 factorial pipelines
         (SNV caller SomaticSniper|MuTect x CNA caller TITAN|Battenberg x PhyloWGS|PyClone|DPClust|sciClone).
         The 4 union/intersect PhyloWGS pipelines (05-08) are left out: they are not factorial.
  loading and inclusion: reuse tools/liu2020_truncal_vs_subclones.py load() (total SNVs >= 20).
  subclones = clones - 1 (clone counts include the clonal node; paper Methods "Clonality classification").
  truncal fraction = clonal SNVs / SNVs used by that pipeline (as supplied).
  1. per tumour (>= 8 of 16 pipelines): range (max - min) across pipelines of subclones and of truncal
     fraction; medians and shares (range >= 2 subclones; range >= 0.3 fraction).
  2. one factor at a time, others fixed: paired difference within tumour, e.g. MuTect - SomaticSniper with
     the same CNA caller and algorithm. Median difference, share of pairs that differ, mean |difference|.
     For the algorithm factor: every algorithm pair, same SNV and CNA caller.
  3. variance share: OLS on dummies, R2 of tumour alone, of pipeline factors alone (SNV + CNA + algorithm
     + all interactions = pipeline id), and of tumour + pipeline id. On tumours with all 16 pipelines.
Output: TSVs + one SVG/PNG figure.

Usage: python3 -I tools/liu2020_pipeline_effect.py <tsv_single_dir> <out_dir>
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("liu", Path(__file__).with_name("liu2020_truncal_vs_subclones.py"))
liu = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(liu)


def main(src, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(liu.load(src))
    df = df[~df["caller"].isin(["Intersect", "Union"])].copy()
    parts = df["pipe"].str.split("-", expand=True)
    df["snv"], df["cna"], df["algo"] = parts[0], parts[1], parts[2]
    df["sub"] = df["clones"] - 1
    assert df["pipe"].nunique() == 16, df["pipe"].unique()

    # pooled by factor level (context only; sample sets differ between pipelines)
    pooled = []
    for fac in ["snv", "cna", "algo"]:
        for lvl, g in df.groupby(fac):
            pooled.append({"factor": fac, "level": lvl, "n_rows": len(g), "median_subclones": g["sub"].median(),
                           "mean_subclones": round(g["sub"].mean(), 2), "share_monoclonal": round((g["sub"] == 0).mean(), 3),
                           "median_truncal_frac": round(g["frac"].median(), 3), "median_snvs_used": g["tot"].median()})
    pd.DataFrame(pooled).to_csv(out / "by_factor_pooled.tsv", sep="\t", index=False)

    # 1. per-tumour range
    g = df.groupby("sample")
    rng = pd.DataFrame({"n_pipes": g.size(), "sub_min": g["sub"].min(), "sub_max": g["sub"].max(),
                        "frac_min": g["frac"].min(), "frac_max": g["frac"].max()})
    rng = rng[rng["n_pipes"] >= 8]
    rng["sub_range"] = rng["sub_max"] - rng["sub_min"]
    rng["frac_range"] = rng["frac_max"] - rng["frac_min"]
    rng.to_csv(out / "per_tumour_range.tsv", sep="\t")
    q = lambda s: f"{s.median():.2f} (Q1 {s.quantile(.25):.2f}, Q3 {s.quantile(.75):.2f})"
    summ = [("tumours (>= 8 pipelines)", len(rng)),
            ("subclone range, median (IQR)", q(rng["sub_range"])),
            ("share subclone range >= 2", round((rng["sub_range"] >= 2).mean(), 3)),
            ("share some pipeline says 0 subclones", round((rng["sub_min"] == 0).mean(), 3)),
            ("truncal fraction range, median (IQR)", q(rng["frac_range"])),
            ("share truncal fraction range >= 0.3", round((rng["frac_range"] >= 0.3).mean(), 3)),
            ("share truncal fraction range >= 0.5", round((rng["frac_range"] >= 0.5).mean(), 3))]
    pd.DataFrame(summ, columns=["metric", "value"]).to_csv(out / "per_tumour_range_summary.tsv", sep="\t", index=False)

    # 2. one factor at a time
    key = df.set_index(["sample", "snv", "cna", "algo"])
    rows = []

    def paired(label, a, b):
        # a, b: dicts of fixed levels; difference b - a
        ka = key.xs(tuple(a.values()), level=list(a.keys()), drop_level=True) if a else key
        kb = key.xs(tuple(b.values()), level=list(b.keys()), drop_level=True) if b else key
        j = ka[["sub", "frac"]].join(kb[["sub", "frac"]], lsuffix="_a", rsuffix="_b", how="inner")
        ds, dfr = j["sub_b"] - j["sub_a"], j["frac_b"] - j["frac_a"]
        rows.append({"comparison": label, "pairs": len(j),
                     "median_d_subclones": ds.median(), "mean_abs_d_subclones": round(ds.abs().mean(), 2),
                     "share_subclones_differ": round((ds != 0).mean(), 3), "share_b_more_subclones": round((ds > 0).mean(), 3),
                     "median_d_truncal": round(dfr.median(), 3), "mean_abs_d_truncal": round(dfr.abs().mean(), 3),
                     "share_abs_d_truncal_ge_0.2": round((dfr.abs() >= 0.2).mean(), 3)})

    paired("SNV caller: MuTect - SomaticSniper (same CNA, algorithm)", {"snv": "SomaticSniper"}, {"snv": "MuTect"})
    paired("CNA caller: Battenberg - TITAN (same SNV, algorithm)", {"cna": "TITAN"}, {"cna": "Battenberg"})
    algos = ["PhyloWGS", "PyClone", "DPClust", "sciClone"]
    for i, a in enumerate(algos):
        for b in algos[i + 1:]:
            paired(f"algorithm: {b} - {a} (same SNV, CNA)", {"algo": a}, {"algo": b})
    pd.DataFrame(rows).to_csv(out / "one_factor_paired.tsv", sep="\t", index=False)

    # 3. variance share on complete tumours
    full = df.groupby("sample").filter(lambda x: len(x) == 16)

    def r2(y, cols):
        X = pd.get_dummies(full[cols].astype(str), drop_first=True).astype(float).to_numpy()
        X = np.column_stack([np.ones(len(full)), X])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ beta
        return 1 - res.var() / y.var()

    vs = []
    for yname, ycol in [("subclones", "sub"), ("truncal fraction", "frac")]:
        y = full[ycol].to_numpy(float)
        vs.append({"outcome": yname, "tumours": full["sample"].nunique(),
                   "R2_tumour": round(r2(y, ["sample"]), 3),
                   "R2_snv": round(r2(y, ["snv"]), 3), "R2_cna": round(r2(y, ["cna"]), 3),
                   "R2_algo": round(r2(y, ["algo"]), 3), "R2_pipeline_id": round(r2(y, ["pipe"]), 3),
                   "R2_tumour+pipeline": round(r2(y, ["sample", "pipe"]), 3)})
    pd.DataFrame(vs).to_csv(out / "variance_share.tsv", sep="\t", index=False)

    # figure: per pipeline, subclone distribution and truncal fraction median
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    order = sorted(df["pipe"].unique(), key=lambda p: (p.split("-")[2], p.split("-")[0], p.split("-")[1]))
    fig, ax = plt.subplots(1, 2, figsize=(13, 6), sharey=True)
    ys = np.arange(len(order))
    cols = ["#e8eef3", "#b7cde0", "#7aa6c9", "#3f78ab", "#1d4b7a"]
    for i, p in enumerate(order):
        s = df.loc[df["pipe"] == p, "sub"]
        left = 0
        for k in range(5):
            share = ((s == k) if k < 4 else (s >= 4)).mean()
            ax[0].barh(i, share, left=left, color=cols[k], edgecolor="white")
            left += share
        f = df.loc[df["pipe"] == p, "frac"]
        ax[1].plot([f.quantile(.25), f.quantile(.75)], [i, i], color="#3f78ab", lw=4, solid_capstyle="butt")
        ax[1].plot(f.median(), i, "o", color="#1d4b7a")
    ax[0].set_yticks(ys, [p.replace("SomaticSniper", "Sniper") for p in order])
    ax[0].set_xlabel("share of tumours"); ax[0].set_title("subclone count (0, 1, 2, 3, 4+)")
    for k, lab in enumerate(["0", "1", "2", "3", "4+"]):
        ax[0].barh(-2, 0, color=cols[k], label=lab)
    ax[0].legend(ncol=5, loc="lower center", bbox_to_anchor=(0.5, -0.24), frameon=False, title="subclones")
    ax[0].set_ylim(-0.7, len(order) - 0.3)
    ax[1].set_xlim(0, 1); ax[1].set_xlabel("truncal SNV fraction (median, IQR)"); ax[1].set_title("truncal fraction")
    for a in ax:
        for y in [3.5, 7.5, 11.5]:
            a.axhline(y, color="#999", lw=.6)
    fig.tight_layout()
    fig.savefig(out / "per_pipeline.svg"); fig.savefig(out / "per_pipeline.png", dpi=130)
    print((out / "per_tumour_range_summary.tsv").read_text())
    print((out / "one_factor_paired.tsv").read_text())
    print((out / "variance_share.tsv").read_text())
    print((out / "by_factor_pooled.tsv").read_text())


if __name__ == "__main__":
    main(*sys.argv[1:3])
