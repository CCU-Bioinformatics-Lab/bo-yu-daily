#!/usr/bin/env python3
"""Five datasets (PCAWG, TCGA Raynaud, TRACERx421, Miles 2020 sc, Morita 2020 sc): does the negative
correlation between subclone number and truncal fraction survive (a) removing the definition effect and
(b) a change of method or sampling where the data allow it? Companion to tools/liu2020_pipeline_effect.py.

Re-analysis; rules fixed before looking at results:
  definition effect: a sample with 0 subclones (1 clone) has truncal fraction 1 by definition.
    Report Spearman rho (permutation 2,000, seed 1) on all samples and on samples with >= 1 subclone.
    Also share of samples with 0 subclones.
  subclone counts per dataset (as published, see README):
    PCAWG   num_subclones (consensus, excludes clonal); is_preferred, nrpcc >= 10; fraction = clonal/(clonal+subclonal).
    CliPP   num_Clusters - 1 on PCAWG samples (same filters, matched by tumour_aliquot_id); fraction = clonal/total.
    TCGA    round(number of clones) - 1 (weighted mean over top-50 PhyloWGS trees, includes root); clonal+subclonal >= 20.
    TRACERx num_subclones; fraction = 1 - perc_subclonal; also *_bootstrapped (read as mean over 2-region subsamples).
    Miles   K - 1 (K = non-WT clones, author definition); fraction = truncal.
    Morita  K2 - 1 (K2 = leaves of SCITE tree); sc fraction = truncal2; bulk fraction = bulk_truncal (independent).
  method / sampling change:
    PCAWG consensus vs CliPP, same sample: paired difference in subclones and fraction; Spearman between
      the two methods; share of samples with equal subclone count.
    TRACERx original vs bootstrapped (tumours with >= 3 regions, where the two differ).
Output: TSVs.

Usage: python3 tools/five_datasets_truncal_method_check.py <benchmark_data_dir> <main_work_dir> <out_dir>
"""
import csv
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def spearman(x, y, n_perm=2000, seed=1):
    x = pd.Series(x).rank().to_numpy()
    y = pd.Series(y).rank().to_numpy()
    if len(x) < 4 or np.std(x) == 0 or np.std(y) == 0:
        return np.nan, np.nan
    r = np.corrcoef(x, y)[0, 1]
    rng = np.random.default_rng(seed)
    hits = sum(abs(np.corrcoef(x, rng.permutation(y))[0, 1]) >= abs(r) for _ in range(n_perm))
    return round(r, 3), round((1 + hits) / (n_perm + 1), 4)


def def_rows(name, df, sub="sub", frac="frac"):
    out = []
    for label, d in [("all", df), ("subclones>=1", df[df[sub] >= 1]), ("subclones>=2", df[df[sub] >= 2])]:
        r, p = spearman(d[sub], d[frac])
        out.append({"dataset": name, "subset": label, "n": len(d), "share_0_subclones": round((df[sub] == 0).mean(), 3),
                    "median_subclones": d[sub].median(), "median_truncal": round(d[frac].median(), 3), "rho": r, "perm_p": p})
    return out


def main(bench, mw, out):
    bench, mw, out = Path(bench), Path(mw), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows, paired = [], []

    # PCAWG consensus
    pc = pd.read_csv(bench / "PCAWG/icgc25k_open/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt", sep="\t")
    pc = pc[(pc["is_preferred"].astype(str).str.upper() == "TRUE") & (pc["nrpcc"] >= 10)].copy()
    pc = pc.dropna(subset=["num_subclones", "num_clonal_snvs", "num_subclonal_snvs"])
    pc["sub"] = pc["num_subclones"].astype(int)
    pc["frac"] = pc["num_clonal_snvs"] / (pc["num_clonal_snvs"] + pc["num_subclonal_snvs"])
    rows += def_rows("PCAWG consensus", pc)

    # CliPP on the same samples
    cl = pd.concat([pd.read_csv(f) for f in sorted((bench / "PCAWG/CliPP_mdacc/result").glob("*.csv"))])
    cl["sub_clipp"] = cl["num_Clusters"] - 1
    cl["frac_clipp"] = cl["num_clonal_snv"] / cl["num_total_snv"]
    m = pc.merge(cl[["samplename", "sub_clipp", "frac_clipp", "num_total_snv"]], left_on="tumour_aliquot_id", right_on="samplename")
    rows += def_rows("PCAWG CliPP (same samples)", m.rename(columns={"sub": "sub_cons", "frac": "frac_cons", "sub_clipp": "sub", "frac_clipp": "frac"}))
    ds, dfr = m["sub_clipp"] - m["sub"], m["frac_clipp"] - m["frac"]
    rs = round(m["sub"].corr(m["sub_clipp"], method="spearman"), 3)
    rf = round(pd.Series(m["frac"]).corr(m["frac_clipp"], method="spearman"), 3)
    paired.append({"comparison": "PCAWG CliPP - consensus (same sample)", "n": len(m),
                   "share_same_subclones": round((ds == 0).mean(), 3), "median_d_subclones": ds.median(),
                   "mean_abs_d_subclones": round(ds.abs().mean(), 2), "share_abs_d_subclones_ge_2": round((ds.abs() >= 2).mean(), 3),
                   "median_d_truncal": round(dfr.median(), 3), "mean_abs_d_truncal": round(dfr.abs().mean(), 3),
                   "share_abs_d_truncal_ge_0.2": round((dfr.abs() >= 0.2).mean(), 3),
                   "rho_subclones_between_methods": rs, "rho_truncal_between_methods": rf})
    m[["tumour_aliquot_id", "histology_abbreviation", "sub", "sub_clipp", "frac", "frac_clipp"]].to_csv(out / "pcawg_consensus_vs_clipp.tsv", sep="\t", index=False)

    # TCGA Raynaud
    tc = pd.read_csv(bench / "TCGA_Raynaud2018/tsv_s008/1_Sheet1.tsv", sep="\t")
    for c in ["number of clones", "number of clonal mutations", "number of subclonal mutations"]:
        tc[c] = pd.to_numeric(tc[c], errors="coerce")
    tc = tc.dropna(subset=["number of clones", "number of clonal mutations", "number of subclonal mutations"])
    tot = tc["number of clonal mutations"] + tc["number of subclonal mutations"]
    tc = tc[tot >= 20].copy()
    tc["sub"] = tc["number of clones"].round().astype(int) - 1
    tc["frac"] = tc["number of clonal mutations"] / (tc["number of clonal mutations"] + tc["number of subclonal mutations"])
    rows += def_rows("TCGA Raynaud (PhyloWGS)", tc)

    # TRACERx
    tx = pd.read_csv(bench / "TRACERx/Frankell2023_zenodo7822002/extracted/figurecode/data/20221110_TRACERx421_evolutionary_metrics.tsv", sep="\t")
    tx = tx.dropna(subset=["num_subclones", "perc_subclonal"]).copy()
    tx["sub"] = tx["num_subclones"]
    tx["frac"] = 1 - tx["perc_subclonal"]
    rows += def_rows("TRACERx421 (CONIPHER, multi-region)", tx)
    tb = tx.dropna(subset=["num_subclones_bootstrapped", "perc_subclonal_bootstrapped"]).copy()
    tb = tb[(tb["num_subclones_bootstrapped"] != tb["num_subclones"]) | (tb["perc_subclonal_bootstrapped"] != tb["perc_subclonal"])]
    tb["sub_b"] = tb["num_subclones_bootstrapped"]
    tb["frac_b"] = 1 - tb["perc_subclonal_bootstrapped"]
    rows += def_rows("TRACERx421 2-region subsample (>=3-region tumours)", tb.rename(columns={"sub": "sub_o", "frac": "frac_o", "sub_b": "sub", "frac_b": "frac"}))
    rows += def_rows("TRACERx421 original, same >=3-region tumours", tb)
    ds, dfr = tb["sub_b"] - tb["sub"], tb["frac_b"] - tb["frac"]
    paired.append({"comparison": "TRACERx 2-region subsample - all regions (same tumour)", "n": len(tb),
                   "share_same_subclones": round((ds.round() == 0).mean(), 3), "median_d_subclones": round(ds.median(), 2),
                   "mean_abs_d_subclones": round(ds.abs().mean(), 2), "share_abs_d_subclones_ge_2": round((ds.abs() >= 2).mean(), 3),
                   "median_d_truncal": round(dfr.median(), 3), "mean_abs_d_truncal": round(dfr.abs().mean(), 3),
                   "share_abs_d_truncal_ge_0.2": round((dfr.abs() >= 0.2).mean(), 3),
                   "rho_subclones_between_methods": round(tb["sub"].corr(tb["sub_b"], method="spearman"), 3),
                   "rho_truncal_between_methods": round(tb["frac"].corr(tb["frac_b"], method="spearman"), 3)})

    # Miles
    mi = pd.read_csv(mw / "lab_report/sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones/per_sample.tsv", sep="\t")
    mi["sub"] = mi["K"] - 1
    mi["frac"] = mi["truncal"]
    rows += def_rows("Miles 2020 (sc panel, K)", mi)

    # Morita
    mo = pd.read_csv(mw / "lab_report/sim_vs_real/2026-11-28_morita2020_sc_truncal_vs_clones/per_patient.tsv", sep="\t")
    mo["sub"] = mo["K2"] - 1
    mo["frac"] = mo["truncal2"]
    rows += def_rows("Morita 2020 sc tree (leaves)", mo)
    mob = mo[pd.to_numeric(mo["bulk_truncal"], errors="coerce").notna()].copy()
    mob["frac"] = pd.to_numeric(mob["bulk_truncal"])
    rows += def_rows("Morita 2020 bulk truncal vs sc leaves", mob)

    pd.DataFrame(rows).to_csv(out / "definition_check.tsv", sep="\t", index=False)
    pd.DataFrame(paired).to_csv(out / "method_change_paired.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print(pd.DataFrame(paired).T.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:4])
