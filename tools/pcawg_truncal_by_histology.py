#!/usr/bin/env python3
"""PCAWG clonal (truncal) SNV fraction per histology.

Input: PCAWG open table icgc_sample_annotations_summary_table.txt
(num_clonal_snvs, num_subclonal_snvs from the PCAWG-11 consensus, Dentro 2021).
Counts are expected (non-integer) values. Fraction = clonal / (clonal + subclonal), one preferred aliquot per donor.
Two sets: all preferred samples, and nrpcc >= 10 (Dentro 2021's powered cutoff).

Usage: python3 -I pcawg_truncal_by_histology.py <table> <out_dir>
"""
import csv
import statistics
import sys
from pathlib import Path


def quantile(xs, q):
    xs = sorted(xs)
    if len(xs) == 1:
        return xs[0]
    pos = q * (len(xs) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (pos - lo)


def summarize(rows):
    by = {}
    for r in rows:
        by.setdefault(r["hist"], []).append(r["frac"])
    out = []
    for h, xs in by.items():
        out.append({
            "histology": h, "n": len(xs),
            "min": min(xs), "p10": quantile(xs, 0.1), "q1": quantile(xs, 0.25),
            "median": statistics.median(xs), "q3": quantile(xs, 0.75),
            "p90": quantile(xs, 0.9), "max": max(xs),
            "frac_eq_1": sum(x == 1.0 for x in xs) / len(xs),
        })
    out.sort(key=lambda d: d["median"])
    allx = [r["frac"] for r in rows]
    out.append({
        "histology": "ALL", "n": len(allx), "min": min(allx), "p10": quantile(allx, 0.1),
        "q1": quantile(allx, 0.25), "median": statistics.median(allx), "q3": quantile(allx, 0.75),
        "p90": quantile(allx, 0.9), "max": max(allx),
        "frac_eq_1": sum(x == 1.0 for x in allx) / len(allx),
    })
    return out


def write(path, table):
    cols = ["histology", "n", "min", "p10", "q1", "median", "q3", "p90", "max", "frac_eq_1"]
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for d in table:
            f.write("\t".join(str(d[c]) if c in ("histology", "n") else f"{d[c]:.3f}" for c in cols) + "\n")


def main():
    table, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, skipped = [], {"not_preferred": 0, "no_snv": 0, "na": 0}
    with open(table) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["is_preferred"] != "TRUE":
                skipped["not_preferred"] += 1
                continue
            try:
                c, s = float(r["num_clonal_snvs"]), float(r["num_subclonal_snvs"])
                nrpcc = float(r["nrpcc"])
            except ValueError:
                skipped["na"] += 1
                continue
            if c + s == 0:
                skipped["no_snv"] += 1
                continue
            rows.append({"hist": r["histology_abbreviation"], "frac": c / (c + s), "nrpcc": nrpcc})
    write(out_dir / "truncal_by_histology_all.tsv", summarize(rows))
    powered = [r for r in rows if r["nrpcc"] >= 10]
    write(out_dir / "truncal_by_histology_nrpcc10.tsv", summarize(powered))
    print(f"kept {len(rows)}, nrpcc>=10 {len(powered)}, skipped {skipped}")


if __name__ == "__main__":
    main()
