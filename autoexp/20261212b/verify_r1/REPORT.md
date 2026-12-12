# 子代理原文（R1 從頭重做方法的獨立驗證，2026-12-13 00:2x）

**Verdict: partially confirmed.** I scored the 150 holdout trees with my own scorer and got the same numbers as claimed. The data is clean and the holdout is fair. But the edge is small and fragile, and it is mostly about choosing branching trees.

**1. Recomputed numbers (exact tree, hpp scored by majority of seeds 1, 4, 5)**
- ours 94/150 (linear 46, branching 48); hpp 85/150 (linear 47, branching 38).
- Discordant 13:4, two-sided exact McNemar p = 0.049. No discrepancy.
- ours wins on 113, 172, 218, 235, 238, 243, 264, 271, 278, 281, 285, 293, 323.
- ours loses on 104, 202, 234, 244.

**2. Leakage: none found**
- ours.py reads only `in/data_hp.tsv` and `in/pairs.tsv`. It never opens truth files, `sim/`, or clone labels.
- `snv_hp` is the observed haplotype (taken from alt reads). hpp gets the same input.
- ours.py was committed at 23:56 in def6c284 and has not changed since. The holdout outputs were written after that. Rerunning s323 gives an identical output.
- Holdout seeds are 101–132, 113–195 and 201–332, so they don't overlap the tuning seeds 1–77.
- The seed lists are simply the first 25 (or 50) linear and branching trees in seed order. I checked them against `shapes*.txt`, so they were not picked by outcome.
- One caveat: the holdout is forced to 50% branching. Naturally only about 35% of these trees branch (110 of 318 simulated), so the real-world gain would be smaller.

**3. Robustness**
- Dropping ours' best wins loses significance quickly:

| ours wins dropped | discordant | p |
|---|---|---|
| 1 | 12:4 | 0.077 |
| 3 | 10:4 | 0.18 |

- Comparing against single hpp seeds: h1 13:5 (p 0.096), h4 13:5 (p 0.096), h5 12:4 (p 0.077). Credit hpp if any seed is right: 12:6 (p 0.24).
- Picking the hpp seed with the highest `log_p` gives the same result as majority (13:4).
- hpp is not stuck on a bad seed: in 12 of the 13 trees ours wins, all three hpp seeds are wrong.
- Of those 13, 10 are branching trees. In 9 of those 10, hpp found the right number of clusters but drew a linear tree.
- hpp has a strong linear bias: when it gets 3 clusters, it calls 19 of 60 branching trees linear and never the reverse. ours is fairly balanced: 7 branching called linear, 3 linear called branching.
- The control rule (keep hpp's clusters, choose branching when the two subclone CCFs sum to 1 or less) scores 74/150: branching 53, but linear only 21. ours beats it 28:8. So ours is not just always choosing branching.

**4. Code**
- There is no hard-coded K=3 and no use of `n_clones`. ours tries K = 1–6 by BIC and also the joint K up to the best K + 1.
- The tuning knobs were set on the 50 tuning trees.

**Other settings in `restart/score_val.txt` (100 kb reads, 25 SNVs/Mb)**
- Against hpp, ours shows no clear gain: hold1 33 vs 30, hold2 65 vs 65.
- On the claim's "g" metric, ours loses to the pa arm (another haploclone variant in that file) at p ≈ 0.01–0.014.
- So the gain shows up only at 20 kb reads and 5 SNVs/Mb.

My scripts and per-tree scores are in `/bip8_disk/boyu114/autoexp_20261212b_data/verify_r1/work/`: `vscore.py`, `an.py`, `rule.py`, `scores.json`.
