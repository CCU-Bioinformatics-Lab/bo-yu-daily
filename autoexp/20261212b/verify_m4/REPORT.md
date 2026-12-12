# 子代理原文（M4 獨立驗證，2026-12-12 23:2x）

**Verdict: partially confirmed.** The counts reproduce exactly and I found no leakage that drives them. But the "majority of 3 haploclone seeds" is effectively one seed, so the robustness claim is weaker than stated.

**1. Recomputed numbers** (my own scorer and Newick parser; nothing imported from the reference)
- Holdout 1 (50 trees): exact hpp 29, pa 32, discordant 3:0 (114, 116, 159).
- Holdout 2 (100 trees): exact hpp 65, pa 71, discordant 6:0 (201, 218, 236, 258, 264, 276).
- Combined 9:0, exact McNemar p = 0.0039. No discrepancy from the claim.
- Every mutation is present in every map.tsv.
- The holdout seed lists are mechanical: the first N linear and the first N branching trees in shapes*.txt. They were not chosen by outcome.

**2. Leakage**
- pairassign.py and the run scripts never read truth.tsv or truth_tree.tsv. Only m4/paircov.py (an analysis script) and the shape scan read the truth.
- The pa and hpp runs use the same input and the same haploclone flags; the only difference is `-c clusters.tsv`.
- One indirect leak: 10,333 pairs in pairs.tsv involve SNVs with zero alt reads (snv_hp NA). For those SNVs the pair itself reveals the true haplotype, and pairassign does use them.
  - I reran pairassign with those pairs removed on all 150 trees. Clusters barely changed.
  - I reran haploclone on the 5 gain trees where clusters did change, with seeds 1 and 3. All stayed exact.
  - Rescoring with NA SNVs excluded gives 3:0 and 7:0. The gains do not depend on the artefact.
- Gain trees are not enriched for NA SNVs: mean 26 per tree vs 31 in the other trees.

**3. Counterexamples**
- **Main flaw:** for both arms, the h1 and h2 map.tsv and map.nwk are byte-identical in all 150 trees. The pre-clustering, and so the pa cluster file, is also identical across seeds. So "≥2 of 3 seeds" always equals the h1 result.
- Seed 3 disagrees with h1 in about 44 of 150 trees and scores far lower: exact 18 of 50 per arm in holdout 1, and 36 (hpp) vs 42 (pa) in holdout 2.
- On seed 3 alone, pa is worse than hpp in 4 holdout-1 trees: 113, 119, 121, 131. Seeds 1 and 2 show no pa losses.
- All 9 gain trees are exact on all 3 seeds for pa and on none for hpp, so no gain hinges on a single seed.

**4. Other observations**
- I ran a no-pairs control (`--no-pairs`, seed 1) on the 9 gain trees: 8 of 9 gains disappear, so the gain does come from the read pairs.
- The exception is tree 264, which pa fixes even without pairs. There the EM empties a cluster around a clone at 0.9% cancer cell fraction (hpp found 4 clones; the truth has 3).
- Seed 3's unexplained underperformance looks like a haploclone sampler or seed-handling issue worth checking separately.

Scratch files are in `/bip8_disk/boyu114/autoexp_20261212b_data/verify_m4/work/`: `myscore.py`, `scores.json`, `filt.txt`, and the folders `nofilt/` and `pa0/`.
