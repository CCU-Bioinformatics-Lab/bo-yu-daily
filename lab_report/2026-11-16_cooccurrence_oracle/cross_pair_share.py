"""§8 (2026-11-17): for each close clone pair (oracle_pairs_clone_pairs.tsv, both sides >= 5 SNVs), the share of
its SNVs that have >= 1 same-HP SNV pair with the other clone, and reads per such pair.
Usage: python3 cross_pair_share.py > cross_pair_share.txt"""
import csv
R = "/bip8_disk/boyu114/diplosim_c4_2026-11-15"
cp = list(csv.DictReader(open("oracle_pairs_clone_pairs.tsv"), delimiter="\t"))
med = lambda v: sorted(v)[len(v) // 2] if v else 0
for dens, name in (("5.3", "center"), ("20", "d20"), ("50", "d50"), ("100", "d100")):
    share, reads, alt = [], [], []
    for r in cp:
        if r["snvs_per_mb"] != dens or min(int(r["n_a"]), int(r["n_b"])) < 5:
            continue
        W = f"{R}/{name}/work/in{r['tree']}"
        cl = {x["mutation_id"]: x["clone"] for x in csv.DictReader(open(f"{W}/truth.tsv"), delimiter="\t")}
        has = set()
        for p in csv.DictReader(open(f"{W}/pairs.tsv"), delimiter="\t"):
            if {cl[p["mutation_i"]], cl[p["mutation_j"]]} == {r["clone_a"], r["clone_b"]}:
                has |= {p["mutation_i"], p["mutation_j"]}
                reads.append(sum(int(p[k]) for k in ("n11", "n10", "n01", "n00")))
                alt.append(int(p["n11"]) + int(p["n10"]) + int(p["n01"]))
        share.append(len(has) / (int(r["n_a"]) + int(r["n_b"])))
    print(f"{dens}/Mb: {len(share)} close clone pairs; SNVs with a cross pair: median {med(share):.1%}, max {max(share):.1%}; "
          f"reads per cross pair median {med(reads)}, alt-carrying median {med(alt)}")
