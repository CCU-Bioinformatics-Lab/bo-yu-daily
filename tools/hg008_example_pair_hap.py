#!/usr/bin/env python3
"""HG008: in each of the 8 clones, which assembly haplotype (hap1 / hap2) carries each SNV of one trunk pair?

tools/hg008_phase_inheritance.py only shows that a pair keeps its cis/trans relation. This script
gives each SNV an absolute haplotype in each clone, without using that SNV's own label:

  1. Candidate pairs: truncal, informative in all 8 clones, trans in all 8, 1-10 kb apart
     (pair_calls.tsv order).
  2. In one clone, the pair sits in one phase block (DeepSomatic PS). Anchors = the other truncal
     SNVs of that block that are phased het in this clone and have one hap label in the GIAB V0.4
     benchmark (INFO HG008Nv63SOMATICVARIANT=chrN_hapK:...; assembly-based, bulk tumour).
  3. The anchors vote on the block orientation: does GT 0|1 mean hap1 or hap2 in this block?
     A clone is oriented with >= MIN_ANCHORS anchors and >= MIN_FRAC of them on one side.
  4. With that orientation, read the haplotype of the two example SNVs from their own GT.
  5. Report the first candidate pair that is oriented in all 8 clones.

The GIAB label of the example SNVs is written next to the result as a second, separate source.

Usage: python3 -I tools/hg008_example_pair_hap.py SNV_PATTERNS_TSV PAIR_CALLS_TSV GIAB_SOMATIC_VCF OUT_TSV
"""
import collections
import csv
import subprocess
import sys

PATTERNS, PAIRS, GIAB, OUT = sys.argv[1:5]
CLONES = ["2D6", "2E6", "3E4", "SC14", "SC24", "SC28", "SC6", "SC9"]
LETTER = dict(zip(CLONES, "ABHCEDGF"))      # weekly-deck names: A 2D6, B 2E6, H 3E4, C SC14, E SC24, D SC28, G SC6, F SC9
MIN_ANCHORS, MIN_FRAC = 3, 0.8
HET = ("0|1", "1|0")


def giab_haps(chrom, lo, hi):
    out = subprocess.run(["tabix", GIAB, f"{chrom}:{lo}-{hi}"], capture_output=True, text=True, check=True).stdout
    haps = {}
    for ln in out.splitlines():
        f = ln.split("\t")
        if len(f[3]) != 1 or len(f[4]) != 1:
            continue
        tag = [x for x in f[7].split(";") if x.startswith("HG008Nv63SOMATICVARIANT=")]
        labels = {v.split("_hap")[1][0] for x in tag for v in x.split("=", 1)[1].split(",") if "_hap" in v}
        if len(labels) == 1:
            haps[int(f[1])] = int(labels.pop())
    return haps


def main():
    truncal = collections.defaultdict(dict)                 # chrom -> pos -> (gts, pss)
    with open(PATTERNS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if len(r["pattern"].split(",")) == len(CLONES) and len(r["ref"]) == 1 and len(r["alt"]) == 1:
                truncal[r["chrom"]][int(r["pos"])] = (r["gt"].split(","), r["ps"].split(","))
    with open(PAIRS) as fh:
        cands = [r for r in csv.DictReader(fh, delimiter="\t")
                 if r["group"] == "truncal" and r["n_informative"] == "8" and r["n_trans"] == "8"
                 and 1_000 <= int(r["dist"]) < 10_000]

    for n_tried, c in enumerate(cands, 1):
        chrom, p1, p2 = c["chrom"], int(c["pos1"]), int(c["pos2"])
        snvs = truncal[chrom]
        rows = []
        for i, clone in enumerate(CLONES):
            ps = snvs[p1][1][i]
            block = [p for p, (g, s) in snvs.items() if s[i] == ps and g[i] in HET and p not in (p1, p2)]
            if not block:
                break
            haps = giab_haps(chrom, min(block), max(block))
            # vote: anchors where GT 0|1 is hap1 (equivalently 1|0 is hap2) against the opposite
            same = sum((snvs[p][0][i] == "0|1") == (haps[p] == 1) for p in block if p in haps)
            n = sum(p in haps for p in block)
            if n < MIN_ANCHORS or max(same, n - same) / n < MIN_FRAC:
                break
            zero_one_is_hap1 = same * 2 > n

            def hap(pos):
                return 1 if (snvs[pos][0][i] == "0|1") == zero_one_is_hap1 else 2

            rows.append([chrom, p1, p2, clone, LETTER[clone], ps, n, max(same, n - same), hap(p1), hap(p2)])
        if len(rows) == len(CLONES):
            own = giab_haps(chrom, p1, p2)
            with open(OUT, "w") as out:
                out.write("chrom\tpos1\tpos2\tclone\tdeck_letter\tphase_set\tn_anchors\tanchors_agree\t"
                          "hap_pos1_in_clone\thap_pos2_in_clone\tgiab_hap_pos1\tgiab_hap_pos2\tcandidates_tried\n")
                for r in rows:
                    out.write("\t".join(map(str, r + [own.get(p1, "NA"), own.get(p2, "NA"), n_tried])) + "\n")
            return
    sys.exit("no candidate pair is oriented in all 8 clones")


if __name__ == "__main__":
    main()
