#!/usr/bin/env python3
"""HG008: does an inherited SNV stay on the same homologous chromosome in every descendant clone?

Each clone's DeepSomatic VCF was phased on its own (HiPhase): GT 0|1 or 1|0 plus a phase set (PS).
HP labels are local to one clone and one phase block, so clones cannot be compared SNV by SNV.
Two SNVs in one phase block do have a label-free relation: same GT = same homolog (cis),
different GT = different homologs (trans). If SNVs keep their homolog through cell division, a pair
of ancestral SNVs must show the same relation in every clone that inherited both.

Rules, fixed before the first run:
  - SNVs: snv_patterns.tsv (PASS calls of tools/hg008_clone_tree.py), chr1-22 and chrX only.
  - Groups: "truncal" = called in all 8 clones; "shared" = one pattern carried by 2-7 clones.
  - Pairs: consecutive SNVs of one group on one chromosome (genome order). No distance limit.
  - A pair is informative in a clone when both GTs are 0|1 or 1|0 and both PS are equal.
  - A pair is comparable when it is informative in >= 2 clones; consistent when all those agree.
  - Chance level if clones were unrelated: 0.5 ** (k - 1) for k informative clones.

Outputs in OUT_DIR: pair_calls.tsv, summary.tsv, by_distance.tsv, clone_matrix.tsv,
discordant_pairs.tsv (with each clone's PURPLE major/minor CN at both SNVs), and two tables added
after the first run to explain the discordant pairs: by_loh.tsv (pairs where an informative clone
has minor CN 0 at either SNV, against the rest) and minority.tsv (which clones disagree).

Usage: python3 -I tools/hg008_phase_inheritance.py HG008_DIR SNV_PATTERNS_TSV OUT_DIR
"""
import collections
import csv
import sys
from pathlib import Path

HG008 = Path(sys.argv[1])
PATTERNS = Path(sys.argv[2])
OUT = Path(sys.argv[3])
CLONES = ["2D6", "2E6", "3E4", "SC14", "SC24", "SC28", "SC6", "SC9"]
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
BINS = [(0, 1_000, "<1 kb"), (1_000, 10_000, "1-10 kb"), (10_000, 100_000, "10-100 kb"),
        (100_000, 10**12, ">=100 kb")]
HET = ("0|1", "1|0")


def purple_segments(name):
    path = next((HG008 / "clones").rglob(f"HG008T-{name}.purple.segment.tsv"))
    segs = collections.defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if int(r["depthWindowCount"]) == 0:
                continue
            major = round(float(r["majorAlleleCopyNumber"]))
            minor = max(0, round(float(r["minorAlleleCopyNumber"])))
            segs[r["chromosome"]].append((int(r["start"]), int(r["end"]), major, minor))
    return segs


def state_at(segs, chrom, pos):
    for s, e, ma, mi in segs.get(chrom, ()):
        if s <= pos <= e:
            return f"{ma}+{mi}"
    return "NA"


def load():
    groups = collections.defaultdict(list)          # (group, pattern, chrom) -> [(pos, gts, pss)]
    with open(PATTERNS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["chrom"] not in CHROMS or len(r["ref"]) != 1 or len(r["alt"]) != 1:
                continue
            n = len(r["pattern"].split(","))
            if n < 2:
                continue
            group = "truncal" if n == len(CLONES) else "shared"
            groups[(group, r["pattern"], r["chrom"])].append(
                (int(r["pos"]), r["gt"].split(","), r["ps"].split(",")))
    return groups


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    groups = load()
    pairs = []
    for (group, pattern, chrom), snvs in groups.items():
        snvs.sort()
        for (p1, g1, s1), (p2, g2, s2) in zip(snvs, snvs[1:]):
            calls = {}
            for i, c in enumerate(CLONES):
                if g1[i] in HET and g2[i] in HET and s1[i] == s2[i] != ".":
                    calls[c] = "cis" if g1[i] == g2[i] else "trans"
            pairs.append(dict(group=group, pattern=pattern, chrom=chrom, pos1=p1, pos2=p2, dist=p2 - p1,
                              calls=calls))

    with open(OUT / "pair_calls.tsv", "w") as fh:
        fh.write("group\tn_carrier_clones\tchrom\tpos1\tpos2\tdist\tn_informative\tn_cis\tn_trans\tconsistent\t"
                 + "\t".join(CLONES) + "\n")
        for p in pairs:
            c = p["calls"]
            ncis = sum(v == "cis" for v in c.values())
            cons = "NA" if len(c) < 2 else ("yes" if ncis in (0, len(c)) else "no")
            p["consistent"] = cons
            fh.write("\t".join(map(str, [p["group"], len(p["pattern"].split(",")), p["chrom"], p["pos1"], p["pos2"],
                                         p["dist"], len(c), ncis, len(c) - ncis, cons]
                                   + [c.get(x, ".") for x in CLONES])) + "\n")

    def tally(sel):
        comp = [p for p in sel if p["consistent"] != "NA"]
        ok = sum(p["consistent"] == "yes" for p in comp)
        chance = sum(0.5 ** (len(p["calls"]) - 1) for p in comp)
        cis = sum(p["consistent"] == "yes" and "cis" in p["calls"].values() for p in comp)
        return len(sel), len(comp), ok, cis, ok - cis, chance

    with open(OUT / "summary.tsv", "w") as fh:
        fh.write("group\tpairs\tcomparable_pairs\tconsistent\tconsistent_cis\tconsistent_trans\tdiscordant\t"
                 "consistent_frac\tchance_frac\n")
        for g in ("truncal", "shared"):
            n, comp, ok, cis, trans, chance = tally([p for p in pairs if p["group"] == g])
            fh.write(f"{g}\t{n}\t{comp}\t{ok}\t{cis}\t{trans}\t{comp - ok}\t"
                     f"{ok / comp if comp else float('nan'):.4f}\t{chance / comp if comp else float('nan'):.4f}\n")

    with open(OUT / "by_distance.tsv", "w") as fh:
        fh.write("group\tdistance\tcomparable_pairs\tconsistent\tconsistent_cis\tconsistent_trans\tdiscordant\t"
                 "consistent_frac\n")
        for g in ("truncal", "shared"):
            for lo, hi, lab in BINS:
                _, comp, ok, cis, trans, _ = tally([p for p in pairs if p["group"] == g and lo <= p["dist"] < hi])
                fh.write(f"{g}\t{lab}\t{comp}\t{ok}\t{cis}\t{trans}\t{comp - ok}\t"
                         f"{ok / comp if comp else float('nan'):.4f}\n")

    # clone x clone agreement on truncal pairs
    with open(OUT / "clone_matrix.tsv", "w") as fh:
        fh.write("clone_a\tclone_b\tpairs_both_informative\tagree\tagree_frac\n")
        for i, a in enumerate(CLONES):
            for b in CLONES[i + 1:]:
                both = [p for p in pairs if p["group"] == "truncal" and a in p["calls"] and b in p["calls"]]
                agree = sum(p["calls"][a] == p["calls"][b] for p in both)
                fh.write(f"{a}\t{b}\t{len(both)}\t{agree}\t{agree / len(both) if both else float('nan'):.4f}\n")

    segs = {c: purple_segments(c) for c in CLONES}
    with open(OUT / "by_loh.tsv", "w") as fh:
        fh.write("group\tloh_in_informative_clone\tcomparable_pairs\tconsistent\tdiscordant\tconsistent_frac\n")
        for g in ("truncal", "shared"):
            for flag in (False, True):
                sel = [p for p in pairs if p["group"] == g and p["consistent"] != "NA" and flag == any(
                    state_at(segs[c], p["chrom"], pos).endswith("+0") for c in p["calls"] for pos in (p["pos1"], p["pos2"]))]
                ok = sum(p["consistent"] == "yes" for p in sel)
                fh.write(f"{g}\t{'yes' if flag else 'no'}\t{len(sel)}\t{ok}\t{len(sel) - ok}\t"
                         f"{ok / len(sel) if sel else float('nan'):.4f}\n")
    minority_n = collections.Counter()
    with open(OUT / "discordant_pairs.tsv", "w") as fh:
        fh.write("group\tchrom\tpos1\tpos2\tdist\tn_cis\tn_trans\tminority_clones\t"
                 + "\t".join(f"{c}_call" for c in CLONES) + "\t" + "\t".join(f"{c}_cn" for c in CLONES) + "\n")
        for p in pairs:
            if p["consistent"] != "no":
                continue
            c = p["calls"]
            ncis = sum(v == "cis" for v in c.values())
            minority = "cis" if ncis * 2 < len(c) else "trans"
            mclones = ",".join(x for x in CLONES if c.get(x) == minority) if ncis * 2 != len(c) else "tie"
            minority_n[(p["group"], mclones)] += 1
            cn = [state_at(segs[x], p["chrom"], p["pos1"]) + "/" + state_at(segs[x], p["chrom"], p["pos2"])
                  for x in CLONES]
            fh.write("\t".join(map(str, [p["group"], p["chrom"], p["pos1"], p["pos2"], p["dist"], ncis, len(c) - ncis,
                                         mclones] + [c.get(x, ".") for x in CLONES] + cn)) + "\n")
    with open(OUT / "minority.tsv", "w") as fh:
        fh.write("group\tminority_clones\tn_minority_clones\tdiscordant_pairs\n")
        for (g, m), n in sorted(minority_n.items(), key=lambda kv: (kv[0][0], -kv[1])):
            fh.write(f"{g}\t{m}\t{'NA' if m == 'tie' else len(m.split(','))}\t{n}\n")


if __name__ == "__main__":
    main()
