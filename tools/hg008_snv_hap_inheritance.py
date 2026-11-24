#!/usr/bin/env python3
"""HG008, copy number 1+1 region: is each SNV inherited by every descendant, and on the same haplotype?

Question (user 2026-11-23, deck page 15 ISA): a main-clone SNV on HP1 -- do all subclones carry it, and
still on HP1? Two independent data sets:

A. 8 single-cell-derived clones (PacBio, DeepSomatic + HiPhase, GT 0|1 / 1|0 with PS).
   HP labels are local to one clone and one phase block, so each block is oriented to the GIAB
   assembly haplotypes (hap1 / hap2) by anchors, then each SNV gets an absolute haplotype per clone.
B. 119 PTA single cells (UG100 short read, unphased VCF): presence only, no haplotype.

Rules, fixed before the first run:
  - SNVs: snv_patterns.tsv (tools/hg008_clone_tree.py PASS calls), single base, chr1-22 and chrX.
  - 1+1 region: NIST CNV v0.6 PASS segment with CN_HAP1 = CN_HAP2 = 1 (bulk p23 tumour).
    Secondary filter: every carrier clone's PURPLE state at the SNV is 1+1 (reported separately).
  - Groups: truncal = called in all 8 clones; branch = the reference-tree clade patterns
    (2D6,2E6,SC14,SC24,SC28,SC6,SC9 / SC14,SC24,SC28,SC9 / SC14,SC28 / 2D6,2E6 / SC24,SC9 /
    2D6,2E6,SC14,SC24,SC28,SC9).
  - Anchors of a block (clone c, phase set s): truncal SNVs in clone c with GT 0|1 or 1|0 and PS s,
    that carry exactly one hap label in the GIAB V0.4 somatic VCF (INFO HG008Nv63SOMATICVARIANT=
    chrN_hapK), excluding the SNV being tested (leave one out).
  - A block is oriented with >= 3 anchors and >= 80% of them on one side (same as
    tools/hg008_example_pair_hap.py). Then the SNV's haplotype in clone c = from its own GT.
  - Per SNV: k = number of carrier clones with an oriented haplotype. Consistent when k >= 2 and all
    k agree. Chance level if clones were unrelated: 0.5 ** (k - 1).
  - Second source: the SNV's own GIAB label (bulk assembly), compared with the clones' majority.
  - Single cells: for 1+1 truncal SNVs, each kept cell's detection rate = called / sites (the cell's
    sensitivity). Per branch: a cell carries the branch when branch rate / truncal rate >= 0.5
    (tools/hg008_sc_clade_test.py rule).

  - (2026-11-24) CNV_PASS_BED = "all" skips the region filter (whole genome); outputs keep the same
    file and column names, where "1p1" then means "all sites".

Usage: python3 -I tools/hg008_snv_hap_inheritance.py HG008_DIR SNV_PATTERNS GIAB_SOMATIC_VCF CNV_PASS_BED SC_CALLS_GZ CELL_SENS_TSV OUT_DIR
Outputs: snv_hap.tsv (one row per SNV x carrier clone), snv_summary.tsv (one row per SNV),
summary.tsv, sc_truncal_1p1.tsv, sc_branch_1p1.tsv
"""
import collections
import csv
import gzip
import subprocess
import sys
from pathlib import Path

HG008, PATTERNS, GIAB, CNV, SC_CALLS, SENS, OUT = sys.argv[1:8]
OUT = Path(OUT)
OUT.mkdir(parents=True, exist_ok=True)
CLONES = ["2D6", "2E6", "3E4", "SC14", "SC24", "SC28", "SC6", "SC9"]
CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
TRUNCAL = ",".join(CLONES)
BRANCHES = ["2D6,2E6,SC14,SC24,SC28,SC6,SC9", "2D6,2E6,SC14,SC24,SC28,SC9", "SC14,SC24,SC28,SC9",
            "SC14,SC28", "2D6,2E6", "SC24,SC9"]
MIN_ANCHORS, MIN_FRAC = 3, 0.8
HET = ("0|1", "1|0")


def segments(rows):
    segs = collections.defaultdict(list)
    for chrom, s, e, val in rows:
        segs[chrom].append((s, e, val))
    for v in segs.values():
        v.sort()
    return segs


def at(segs, chrom, pos):
    if segs is None:  # CNV_PASS_BED = "all": whole genome, every site counts as in the region
        return (1, 1)
    for s, e, val in segs.get(chrom, ()):
        if s < pos <= e:
            return val
    return None


def nist_cn():
    if CNV == "all":
        return None
    rows = []
    for r in csv.reader(open(CNV), delimiter="\t"):
        rows.append((r[0], int(r[1]), int(r[2]), (int(r[4]), int(r[5]))))
    return segments(rows)


def purple(name):
    path = next((Path(HG008) / "clones").rglob(f"HG008T-{name}.purple.segment.tsv"))
    rows = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        if int(r["depthWindowCount"]) == 0:
            continue
        ma = round(float(r["majorAlleleCopyNumber"]))
        mi = max(0, round(float(r["minorAlleleCopyNumber"])))
        rows.append((r["chromosome"], int(r["start"]) - 1, int(r["end"]), (ma, mi)))
    return segments(rows)


def giab_labels():
    out = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/HG008Nv63SOMATICVARIANT\n", GIAB],
                         capture_output=True, text=True, check=True).stdout
    lab = {}
    for ln in out.splitlines():
        chrom, pos, ref, alt, tag = ln.split("\t")
        if len(ref) != 1 or len(alt) != 1 or tag == ".":
            continue
        haps = {v.split("_hap")[1][0] for v in tag.split(",") if "_hap" in v}
        if len(haps) == 1:
            lab[(chrom, int(pos))] = int(haps.pop())
    return lab


def main():
    cn = nist_cn()
    pur = {c: purple(c) for c in CLONES}
    lab = giab_labels()
    snvs = {}
    for r in csv.DictReader(open(PATTERNS), delimiter="\t"):
        if r["chrom"] not in CHROMS or len(r["ref"]) != 1 or len(r["alt"]) != 1:
            continue
        snvs[(r["chrom"], int(r["pos"]))] = (r["pattern"], r["gt"].split(","), r["ps"].split(","))

    # anchors per (clone, chrom, PS): truncal SNVs with a GIAB hap label
    blocks = collections.defaultdict(list)
    for key, (pat, gts, pss) in snvs.items():
        if pat != TRUNCAL or key not in lab:
            continue
        for i in range(len(CLONES)):
            if gts[i] in HET and pss[i] != ".":
                blocks[(i, key[0], pss[i])].append(key)

    per_clone = open(OUT / "snv_hap.tsv", "w")
    per_clone.write("chrom\tpos\tgroup\tpattern\tclone\tgt\tps\tn_anchors\tanchors_agree\thap\n")
    per_snv = open(OUT / "snv_summary.tsv", "w")
    per_snv.write("chrom\tpos\tgroup\tpattern\tn_carriers\tall_carriers_purple_1p1\tn_oriented\thap1\thap2\t"
                  "consistent\tmajority\tgiab_hap\tgiab_agrees\n")
    stats = collections.defaultdict(collections.Counter)
    for (chrom, pos), (pat, gts, pss) in sorted(snvs.items()):
        if pat == TRUNCAL:
            group = "truncal"
        elif pat in BRANCHES:
            group = "branch"
        else:
            continue
        if at(cn, chrom, pos) != (1, 1):
            continue
        carriers = pat.split(",")
        pur11 = all(at(pur[c], chrom, pos) == (1, 1) for c in carriers)
        haps = []
        for c in carriers:
            i = CLONES.index(c)
            hap, n, agree = "NA", 0, 0
            if gts[i] in HET and pss[i] != ".":
                anc = [a for a in blocks.get((i, chrom, pss[i]), []) if a != (chrom, pos)]
                n = len(anc)
                same = sum((snvs[a][1][i] == "0|1") == (lab[a] == 1) for a in anc)
                agree = max(same, n - same)
                if n >= MIN_ANCHORS and agree / n >= MIN_FRAC:
                    zero_one_is_hap1 = same * 2 > n
                    hap = 1 if (gts[i] == "0|1") == zero_one_is_hap1 else 2
                    haps.append(hap)
            per_clone.write(f"{chrom}\t{pos}\t{group}\t{pat}\t{c}\t{gts[i]}\t{pss[i]}\t{n}\t{agree}\t{hap}\n")
        k, h1 = len(haps), haps.count(1)
        consistent = "NA" if k < 2 else ("yes" if h1 in (0, k) else "no")
        majority = "NA" if k == 0 or h1 * 2 == k else (1 if h1 * 2 > k else 2)
        g = lab.get((chrom, pos), "NA")
        gagree = "NA" if g == "NA" or majority == "NA" else ("yes" if g == majority else "no")
        per_snv.write(f"{chrom}\t{pos}\t{group}\t{pat}\t{len(carriers)}\t{pur11}\t{k}\t{h1}\t{k - h1}\t"
                      f"{consistent}\t{majority}\t{g}\t{gagree}\n")
        for sub in ("all", "purple_1p1") if pur11 else ("all",):
            s = stats[(group, sub)]
            s["snvs"] += 1
            s["k_ge2"] += k >= 2
            s["all_carriers_oriented"] += k == len(carriers) and k >= 2
            s["all_carriers_oriented_consistent"] += k == len(carriers) and k >= 2 and consistent == "yes"
            s["consistent"] += consistent == "yes"
            s["discordant"] += consistent == "no"
            s["chance_sum"] += 0.5 ** (k - 1) if k >= 2 else 0
            s["giab_compared"] += gagree != "NA"
            s["giab_agree"] += gagree == "yes"
            s[f"majority_hap{majority}"] += majority != "NA"
    per_clone.close()
    per_snv.close()
    with open(OUT / "summary.tsv", "w") as fh:
        fh.write("group\tfilter\tsnvs\tk_ge2\tconsistent\tdiscordant\tconsistent_frac\tchance_frac\t"
                 "all_carriers_oriented\tall_carriers_oriented_consistent\tgiab_compared\tgiab_agree\t"
                 "majority_hap1\tmajority_hap2\n")
        for (group, sub), s in sorted(stats.items()):
            kk = s["k_ge2"]
            fh.write(f"{group}\t{sub}\t{s['snvs']}\t{kk}\t{s['consistent']}\t{s['discordant']}\t"
                     f"{s['consistent'] / kk if kk else float('nan'):.4f}\t{s['chance_sum'] / kk if kk else float('nan'):.4f}\t"
                     f"{s['all_carriers_oriented']}\t{s['all_carriers_oriented_consistent']}\t{s['giab_compared']}\t"
                     f"{s['giab_agree']}\t{s['majority_hap1']}\t{s['majority_hap2']}\n")

    # B. single cells, presence only
    kept = {r["cell"] for r in csv.DictReader(open(SENS), delimiter="\t") if r["kept"] == "1"}
    sites = collections.defaultdict(set)
    for (chrom, pos), (pat, _, _) in snvs.items():
        if (pat == TRUNCAL or pat in BRANCHES) and at(cn, chrom, pos) == (1, 1):
            sites[pat].add((chrom, pos))
    called = collections.defaultdict(lambda: collections.defaultdict(int))
    with gzip.open(SC_CALLS, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = (r["chrom"], int(r["pos"]))
            if r["cell"] in kept and key in sites.get(r["pattern"], ()):
                called[r["cell"]][r["pattern"]] += 1
    nt = len(sites[TRUNCAL])
    with open(OUT / "sc_truncal_1p1.tsv", "w") as fh:
        fh.write("cell\ttruncal_1p1_called\ttruncal_1p1_sites\tdetection_rate\n")
        for c in sorted(kept):
            fh.write(f"{c}\t{called[c][TRUNCAL]}\t{nt}\t{called[c][TRUNCAL] / nt:.4f}\n")
    with open(OUT / "sc_branch_1p1.tsv", "w") as fh:
        fh.write("branch\tsites_1p1\tcarrier_cells\tuncertain_cells\tnon_carrier_cells\n")
        for b in BRANCHES:
            n = len(sites[b])
            cnt = collections.Counter()
            for c in kept:
                tr = called[c][TRUNCAL] / nt
                rel = (called[c][b] / n) / tr if n and tr else float("nan")
                cnt["carrier" if rel >= 0.5 else "non" if rel <= 0.2 else "uncertain"] += 1
            fh.write(f"{b}\t{n}\t{cnt['carrier']}\t{cnt['uncertain']}\t{cnt['non']}\n")


if __name__ == "__main__":
    main()
