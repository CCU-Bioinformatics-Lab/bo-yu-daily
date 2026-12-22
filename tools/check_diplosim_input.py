#!/usr/bin/env python3
"""Compare what the method is given (diplosim_to_haploclone.py output) with the simulator's own table, field by field (2026-12-22).
Prints `FIELD <name> <ok|bad> <note>` lines for autoexp `gate input`; exit 1 when a field is bad.
usage: python3 tools/check_diplosim_input.py <pairs of DIPLOSIM_DIR IN_DIR ...>
Deliberately broken input for --bad: convert with --legacy-cn (copy number cut to whole numbers) data that has subclonal CN."""
import collections, csv, sys
CN_TOL, SHARE = 0.15, 0.02      # copies (5 x the converter's default error, SD 0.03); share of SNVs allowed outside it
t = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
n, bad = collections.Counter(), collections.Counter()
for sim_dir, in_dir in zip(sys.argv[1::2], sys.argv[2::2]):
    sim = {f"m{r['VAR_POS']}": r for r in t(f"{sim_dir}/diplosim.tsv")}; got = t(f"{in_dir}/data_hp.tsv")
    n["snv_set"] += 1; bad["snv_set"] += {r["mutation_id"] for r in got} != set(sim)
    seg = {r["segment_id"]: r for r in t(f"{in_dir}/segments.tsv")} if got and "segment_id" in got[0] else {}
    around = {}                 # copy number of the real SNVs left and right of each artefact SNV
    order = sorted(sim.items(), key=lambda x: (x[1]["CHR"], int(x[1]["POS"])))
    for step in (order, order[::-1]):
        last = (None, None)
        for m, r in step:
            if r["CLUSTER"] == "0": around.setdefault(m, []).append(last[1] if last[0] == r["CHR"] else None)
            else: last = (r["CHR"], (float(r["CN_A"]), float(r["CN_B"])))
    for r in got:
        s = sim.get(r["mutation_id"])
        if not s: continue
        give = (float(r.get("cnm_hp1") or r["cn_hp1"]), float(r.get("cnm_hp2") or r["cn_hp2"])); true = (float(s["CN_A"]), float(s["CN_B"]))
        far = lambda c: max(abs(give[0] - c[0]), abs(give[1] - c[1])) > CN_TOL
        n["read_counts"] += 1; bad["read_counts"] += [int(r[c]) for c in ("ref_hp1", "alt_hp1", "ref_hp2", "alt_hp2")] != [int(float(s[c])) for c in ("HP1_REF", "HP1_ALT", "HP2_REF", "HP2_ALT")]
        n["purity"] += 1; bad["purity"] += abs(float(r["tumour_content"]) - float(s["PURITY"])) > 0.01
        if s["CLUSTER"] == "0":
            near = [c for c in around[r["mutation_id"]] if c]
            n["artefact_cn"] += 1; bad["artefact_cn"] += bool(near) and all(far(c) for c in near)
        else:
            n["copy_number"] += 1; bad["copy_number"] += far(true)
            if seg:
                g = seg[r["segment_id"]]; f = float(g["phi"])
                n["segment_states"] += 1; bad["segment_states"] += any(abs(int(g[f"a_{h}"]) * (1 - f) + int(g[f"b_{h}"]) * f - c) > CN_TOL for h, c in zip(("hp1", "hp2"), true))
    if seg:
        want = collections.Counter(); have = collections.Counter()
        for q in t(f"{sim_dir}/diplosim_pairs.tsv"): want[f"m{q['VAR_POS_I']}", f"m{q['VAR_POS_J']}", q["HAP"], q["N11"], q["N10"], q["N01"], q["N00"]] += 1
        for q in t(f"{in_dir}/pairs.tsv"): have[q["mutation_i"], q["mutation_j"], q["hap"], q["n11"], q["n10"], q["n01"], q["n00"]] += 1
        n["read_pairs"] += 1; bad["read_pairs"] += want != have
fail = False
for f in n:
    b = bad[f] / n[f] > (SHARE if f in ("copy_number", "segment_states", "artefact_cn") else 0); fail |= b
    print(f"FIELD {f} {'bad' if b else 'ok'} {bad[f]}/{n[f]} differ from the simulator")
sys.exit(fail)
