"""COLO829 T2T (Sohn 2026): does a haplotype with more depth carry more somatic SNVs per Mb?

Per-haplotype depth comes from the VCF itself: reads are aligned to the donor-specific
diploid assembly, so DP at a hap1 SNV counts hap1 reads only. CN is the authors' per-haplotype
CBS label (INFO/CN).

Usage: python3 -I tools/colo829_hp_depth_snv.py <somatic_snvs.vcf.gz> <out_dir>
"""
import gzip
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

GAP = 5_000_000  # break a run at gaps longer than this (same rule as colo829_hap_snv_ratio.py)
MIN_SNV = 20  # runs with fewer SNVs are dropped
LATE_VAF = 0.75  # VAF below this on a CN>=2 haplotype = on some copies only = after the gain

PAIRS = {
    "chr1": (["haplotype1-0000012"], ["haplotype2-0000059"]),
    "chr3": (["haplotype1-0000011"], ["haplotype2-0000058"]),
    "chr4": (["haplotype1-0000013"], ["haplotype2-0000060"]),
    "chr14": (["haplotype1-0000018"], ["haplotype2-0000070"]),
    "chr16": (["haplotype1-0000008", "haplotype1-0000016"],
              ["haplotype2-0000055", "haplotype2-0000046", "haplotype2-0000067", "haplotype2-0000066"]),
}
LENGTH_PAIRS_TSV = "lab_report/hp_snv_ratio/2026-11-06_colo829_hap_snv_ratio/homolog_pairs.tsv"


def read_vcf(path):
    by_contig = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            by_contig[f[0]].append((int(f[1]), info.get("CN", "NA"), int(fmt["DP"]), float(fmt["VAF"])))
    for v in by_contig.values():
        v.sort()
    return by_contig


def runs(by_contig):
    out = []
    for contig, snvs in by_contig.items():
        cur = [snvs[0]]
        for s in snvs[1:]:
            if s[1] != cur[-1][1] or s[0] - cur[-1][0] > GAP:
                out.append((contig, cur))
                cur = []
            cur.append(s)
        out.append((contig, cur))
    rows = []
    for contig, r in out:
        if len(r) < MIN_SNV:
            continue
        n = len(r)
        # span plus one mean spacing, so a run of n SNVs gets n intervals
        span = (r[-1][0] - r[0][0]) * n / (n - 1)
        rows.append({
            "contig": contig, "hap": contig[:10], "cn": r[0][1], "start": r[0][0], "end": r[-1][0],
            "n_snv": n, "span_mb": span / 1e6, "density": n / (span / 1e6),
            "median_dp": st.median(x[2] for x in r),
            "late_frac": sum(x[3] < LATE_VAF for x in r) / n,
        })
    return rows


def poisson_ci(k, z=1.96):
    lo = (math.sqrt(k) - z / 2) ** 2 if k > 0 else 0.0
    hi = (math.sqrt(k + 1) + z / 2) ** 2
    return lo, hi


def by_cn(rows):
    agg = defaultdict(lambda: {"n": 0, "mb": 0.0, "late": 0.0, "dp": []})
    for r in rows:
        for key in ((r["hap"], r["cn"]), ("both", r["cn"])):
            a = agg[key]
            a["n"] += r["n_snv"]
            a["mb"] += r["span_mb"]
            a["late"] += r["late_frac"] * r["n_snv"]
            a["dp"].append((r["median_dp"], r["n_snv"]))
    out = []
    for (hap, cn), a in sorted(agg.items()):
        lo, hi = poisson_ci(a["n"])
        dps = sorted(a["dp"])
        half, acc, wmed = a["n"] / 2, 0, None
        for dp, w in dps:
            acc += w
            if acc >= half:
                wmed = dp
                break
        out.append({
            "hap": hap, "cn": cn, "n_snv": a["n"], "mb": round(a["mb"], 1),
            "density": round(a["n"] / a["mb"], 3),
            "ci_low": round(lo / a["mb"], 3), "ci_high": round(hi / a["mb"], 3),
            "early_density": round((a["n"] - a["late"]) / a["mb"], 3),
            "late_density": round(a["late"] / a["mb"], 3),
            "median_dp": wmed,
        })
    return out


def load_pairs():
    pairs = dict(PAIRS)
    for line in open(LENGTH_PAIRS_TSV).read().splitlines()[1:]:
        f = line.split("\t")
        if f[1] == "length":
            pairs[f[0]] = ([f[2]], [f[3]])
    return pairs


def pair_rows(by_contig, rows):
    span = defaultdict(float)
    for r in rows:
        span[r["contig"]] += r["span_mb"]
    out = []
    for name, (h1, h2) in load_pairs().items():
        side = []
        for contigs in (h1, h2):
            snvs = [s for c in contigs for s in by_contig.get(c, [])]
            mb = sum(span[c] for c in contigs)
            side.append((len(snvs), st.median(s[2] for s in snvs) if snvs else None, mb))
        (n1, d1, mb1), (n2, d2, mb2) = side
        both = n1 >= MIN_SNV and n2 >= MIN_SNV
        out.append({
            "pair": name, "hap1_snv": n1, "hap2_snv": n2,
            "hap1_median_dp": d1, "hap2_median_dp": d2,
            "depth_share_hap1": round(d1 / (d1 + d2), 3) if both else None,
            "snv_share_hap1": round(n1 / (n1 + n2), 3) if n1 + n2 else None,
            "density_share_hap1": round((n1 / mb1) / (n1 / mb1 + n2 / mb2), 3) if both else None,
            "one_side_empty": not both,
        })
    return out


def write_tsv(path, rows):
    keys = list(rows[0])
    with open(path, "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join("" if r[k] is None else (f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]))
                               for k in keys) + "\n")


def main():
    vcf, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    by_contig = read_vcf(vcf)
    rows = runs(by_contig)
    write_tsv(out / "cn_runs.tsv", rows)
    write_tsv(out / "density_by_cn.tsv", by_cn(rows))
    write_tsv(out / "pairs_depth.tsv", pair_rows(by_contig, rows))
    kept = sum(r["n_snv"] for r in rows)
    total = sum(len(v) for v in by_contig.values())
    print(f"runs {len(rows)}, SNVs in runs {kept}/{total}")


if __name__ == "__main__":
    main()
