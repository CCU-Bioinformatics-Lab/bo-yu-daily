#!/usr/bin/env python3
"""Turn one diplosim run into haploclone input, keeping the truth in separate files (2026-11-12).

Input: a diplosim output directory (<name>.tsv, <name>_treeedges.tsv, <name>_cloneprops.tsv).
Writes to OUT_DIR:
  data.tsv     PhyClone format for --hp-mode base: mutation_id, sample_id, ref_counts, alt_counts,
               major_cn, minor_cn, normal_cn, tumour_content. No truth.
  data_hp.tsv  data.tsv + the A1 columns: snv_hp, cn_hp1, cn_hp2, ref/alt_hp1, ref/alt_hp2,
               ref/alt_unphased (always 0: diplosim has no unphased reads, DECISIONS 2026-11-06).
               snv_hp is the observed HP, the one carrying alt reads; "NA" when there is no alt read.
  truth.tsv    mutation_id, clone (where the SNV arose = diplosim CLUSTER; 0 = artefact SNV from
               --noise-profile), allele (A = HP1, B = HP2, NA for artefacts), true_ccf
  truth_tree.tsv  clone, parent, true_ccf (normal excluded; the truncal clone has parent "root")
  When the run has <name>_pairs.tsv (diplosim --read-length, 2026-11-15), also the haploclone C4
  inputs: pairs.tsv (mutation_i, mutation_j, hap, n11, n10, n01, n00), segments.tsv and a
  segment_id column in data_hp.tsv. Without copy-number events: one segment "s1", 1+1, phi 0.

tumour_content is diplosim's true purity, as PhyClone expects a given purity.
Copy number (2026-12-22; data without copy-number events is unchanged). CN_A / CN_B (A = HP1) are means
over the tumour cells, e.g. 1.36 = 36% of the cells have one copy more. The output imitates a caller:
  - neighbouring SNVs with the same CN_A / CN_B form one segment (meant for diplosim --cn-contiguous);
    an artefact SNV takes the segment it lies in (diplosim always labels it 1+1, which gives it away)
  - each segment and HP gets one Gaussian error (--cn-error, SD in copies): the exact fraction
    would hand the clone's CCF to the method
  - within CN_SNAP of a whole number = clonal, reported as that number; otherwise subclonal: two states
    (a = most cells, b = the rest) with phi = share of tumour cells in b
  cn_hp1 / cn_hp2 (and major / minor_cn): copies in most cells. cnm_hp1 / cnm_hp2: the reported mean.
Until 2026-12-22 the means were cut to whole numbers (1.36 -> 1, 0.64 -> 0) and segments.tsv said 1+1
everywhere; --legacy-cn gives that output, to reproduce older runs.

Usage: python3 tools/diplosim_to_haploclone.py DIPLOSIM_OUT_DIR OUT_DIR [NAME] [--cn-error SD] [--cn-seed N] [--legacy-cn]
"""
import argparse
import csv
import random
from collections import defaultdict
from pathlib import Path

CN_SNAP = 0.1
ap = argparse.ArgumentParser()
ap.add_argument("src", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("name", nargs="?", default="diplosim")
ap.add_argument("--cn-error", type=float, default=0.03, help="SD of the copy-number error per segment and HP")
ap.add_argument("--cn-seed", type=int, default=1)
ap.add_argument("--legacy-cn", action="store_true", help="whole-number cut and one 1+1 segment, as before 2026-12-22")
args = ap.parse_args()
src, out, name = args.src, args.out, args.name
out.mkdir(parents=True, exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
rows = tsv(src / f"{name}.tsv")
edges = tsv(src / f"{name}_treeedges.tsv")
props = {r["Clone"]: (float(r["Proportion"]), r["Is_Normal"] == "Yes") for r in tsv(src / f"{name}_cloneprops.tsv")}

base_cols = ["mutation_id", "sample_id", "ref_counts", "alt_counts", "major_cn", "minor_cn", "normal_cn", "tumour_content"]
hp_cols = base_cols + ["snv_hp", "cn_hp1", "cn_hp2", "ref_hp1", "alt_hp1", "ref_hp2", "alt_hp2", "ref_unphased", "alt_unphased"]


def call(mean, rng):
    """One HP of one segment: reported mean, copies in most cells, copies in the rest, share of the rest."""
    x = max(0.0, mean + rng.gauss(0, args.cn_error)) if args.cn_error > 0 else mean
    k = int(x + 0.5)
    if abs(x - k) < CN_SNAP:
        return k, k, k, 0.0
    return round(x, 4), k, k + (1 if x > k else -1), abs(x - k)


def call_segments():
    """VAR_POS -> segment id, and segment id -> (HP1 call, HP2 call)."""
    seg_of, segs, rng = {}, {}, random.Random(args.cn_seed)
    order = sorted(rows, key=lambda r: (r["CHR"], int(r["POS"])))
    chrom, state, sid, waiting = None, None, None, []
    for r in order:
        if r["CHR"] != chrom:
            assert not waiting, f"only artefact SNVs on chromosome {chrom}"
            chrom, state, sid = r["CHR"], None, None
        if r["CLUSTER"] == "0":     # artefact: the segment around it (the next one at a chromosome start)
            if sid:
                seg_of[r["VAR_POS"]] = sid
            else:
                waiting.append(r["VAR_POS"])
            continue
        if (r["CN_A"], r["CN_B"]) != state:
            state = (r["CN_A"], r["CN_B"])
            sid = f"s{len(segs) + 1}"
            segs[sid] = (call(float(r["CN_A"]), rng), call(float(r["CN_B"]), rng))
        for v in [*waiting, r["VAR_POS"]]:
            seg_of[v] = sid
        waiting = []
    assert not waiting, f"only artefact SNVs on chromosome {chrom}"
    return seg_of, segs


has_cn = not args.legacy_cn and any(float(r[c]) != 1 for r in rows for c in ("CN_A", "CN_B"))
if has_cn:
    seg_of, segs = call_segments()
    hp_cols += ["cnm_hp1", "cnm_hp2"]
base, hp, truth = [], [], []
for r in rows:
    i = lambda c: int(float(r[c]))
    if has_cn:
        c1, c2 = segs[seg_of[r["VAR_POS"]]]
        cn_a, cn_b = c1[1], c2[1]
    else:
        cn_a, cn_b = i("CN_A"), i("CN_B")
    rec = {"mutation_id": f"m{r['VAR_POS']}", "sample_id": "S1", "ref_counts": i("REF_COUNT"), "alt_counts": i("VAR_COUNT"),
           "major_cn": max(cn_a, cn_b), "minor_cn": min(cn_a, cn_b), "normal_cn": 2, "tumour_content": r["PURITY"]}
    assert rec["ref_counts"] == i("HP1_REF") + i("HP2_REF") and rec["alt_counts"] == i("HP1_ALT") + i("HP2_ALT")
    a1, a2 = i("HP1_ALT"), i("HP2_ALT")
    # --noise-profile (diplosim 2026-12-13) mis-tags reads and adds artefacts, so alt can sit on both
    # HPs: the observed HP is the one with more alt reads ("NA" on a tie or no alt).
    observed = "HP1" if a1 > a2 else "HP2" if a2 > a1 else "NA"
    base.append(rec)
    hp.append({**rec, "snv_hp": observed, "cn_hp1": cn_a, "cn_hp2": cn_b, "ref_hp1": i("HP1_REF"), "alt_hp1": a1,
               "ref_hp2": i("HP2_REF"), "alt_hp2": a2, "ref_unphased": 0, "alt_unphased": 0,
               **({"cnm_hp1": c1[0], "cnm_hp2": c2[0]} if has_cn else {})})
    truth.append({"mutation_id": rec["mutation_id"], "clone": r["CLUSTER"], "allele": r["ALLELE"], "true_ccf": r["TRUE_CCF"]})

pairs_src = src / f"{name}_pairs.tsv"
if pairs_src.exists():   # without copy-number events one 1+1 segment holds all
    hp_cols = hp_cols + ["segment_id"]
    for r in hp:
        r["segment_id"] = seg_of[r["mutation_id"][1:]] if has_cn else "s1"
    pairs = [{"mutation_i": f"m{q['VAR_POS_I']}", "mutation_j": f"m{q['VAR_POS_J']}", "hap": q["HAP"],
              "n11": q["N11"], "n10": q["N10"], "n01": q["N01"], "n00": q["N00"]} for q in tsv(pairs_src)]
    with open(out / "pairs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, ["mutation_i", "mutation_j", "hap", "n11", "n10", "n01", "n00"], delimiter="\t")
        w.writeheader()
        w.writerows(pairs)
    with open(out / "segments.tsv", "w") as f:
        f.write("segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\n")
        for sid, (c1, c2) in segs.items() if has_cn else [("s1", ((1, 1, 1, 0), (1, 1, 1, 0)))]:
            part = [c[3] for c in (c1, c2) if c[3] > 0]    # both HPs subclonal: taken as one event
            phi = f"{sum(part) / len(part):.4f}" if part else "0"
            f.write(f"{sid}\tS1\t{c1[1]}\t{c2[1]}\t{c1[2]}\t{c2[2]}\t{phi}\n")
    print(f"{len(pairs)} SNV pairs -> pairs.tsv, segments.tsv")

for fname, cols, data in (("data.tsv", base_cols, base), ("data_hp.tsv", hp_cols, hp),
                          ("truth.tsv", ["mutation_id", "clone", "allele", "true_ccf"], truth)):
    with open(out / fname, "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t")
        w.writeheader()
        w.writerows(data)

root = next(c for c, (_, normal) in props.items() if normal)
purity = 1 - props[root][0]
children = defaultdict(list)
parent = {}
for e in edges:
    children[e["Parent"]].append(e["Child"])
    parent[e["Child"]] = e["Parent"]


def subtree(n):
    return [n] + [m for c in children[n] for m in subtree(c)]


with open(out / "truth_tree.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["clone", "parent", "true_ccf"])
    for c in subtree(root)[1:]:
        w.writerow([c, "root" if parent[c] == root else parent[c], round(sum(props[m][0] for m in subtree(c)) / purity, 4)])
n_na = sum(r["snv_hp"] == "NA" for r in hp)
print(f"{len(base)} SNVs, purity {float(rows[0]['PURITY']):.3f}, {len(props) - 1} clones, snv_hp NA {n_na}")
