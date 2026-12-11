> 子代理原文（獨立驗證），主代理 2026-12-11 照原文存檔。

The counts reproduce exactly, but the claim overstates what they show. About half of F1's "right count" trees do not have the right clusters, and the comparison mixes up HP information with a change of clustering algorithm.

Scripts and outputs are in /bip8_disk/boyu114/main_work/autoexp/20261211/verify_1/work/: v.py writes k.tsv, v2.py writes s.tsv, v3.py writes b.tsv. I wrote my own k_oracle and counted raw cluster ids; I did not use paired.py.

**1. Discordant counts reproduce exactly.** Trees where only F1 is right vs only F0 is right: cn11 50 vs 2, cnmod 34 vs 1, cnloh 40 vs 2.
- Total right: F1 76 / 66 / 84, F0 28 / 33 / 46 (out of 160 each).
- Pure-subclone totals match score.tsv: F1 67 / 74 / 59, F0 36 / 45 / 34. Trees with more pure subclones: F1 30 / 28 / 23, F0 1 / 2 / 2.

**2. Fairness of F0**
- Same inputs: F0 and F1 get the same SNVs in the same order, and major+minor equals cn_hp1+cn_hp2 everywhere I checked (4 scenarios at purity 0.5, o200, ~71k SNVs). All cluster files are complete. No errors in any o200/o300 pv_s*.log, and all 20/20 runs exist.
- **Handicap 1, wrong noise model.** The simulated reads are plain binomial: dispersion index of trunk SNVs is 0.88–1.05 (cn11, purity 0.9). PyClone-VI was still run with `-d beta-binomial`, which tends to merge clusters. F0 is almost always 2 clusters and never above k_oracle; it under-splits in 132 / 127 / 114 trees. I tried rerunning PyClone-VI with `-d binomial` on all 480 cn11/cnmod/cnloh trees, but the permission check blocked it, so this is **untested**. On one tree (cn11 purity 0.5 seed 216) binomial still gave 2 clusters.
- **Handicap 2, two variables change at once.** F0 vs F1 changes the data (total reads vs HP) and the clusterer (PyClone-VI vs haploclone's own pre-clustering). LOG.md line 27 planned a "same clusterer, fake HP from total reads" control; it was never run. F1m2 uses the same HP data with a different clusterer. Its wins over F0 are much smaller: 12 vs 1, 16 vs 2, and cnloh 7 vs 4. So a large part of F1's edge looks like the algorithm, not HP.
- **k_oracle bias is small.** I made a version that uses total reads on 1+1 SNVs. It agrees with the HP version in 149 / 139 / 149 trees, and where they differ the total-read one is lower. Scored against it, F1 still wins 51–4, 41–1, 44–2.
- Against k_true, F1 still leads: 29–0, 18–0, 17–1.

**3. Counterexamples**
- **Right count, wrong clusters.** I required each oracle group and each predicted cluster to be the majority home of exactly one of the other. Many count-right trees fail this: F1 41/76, 33/66, 40/84; F0 8/28, 18/33, 16/46.
- On that stricter test F1 still wins, but by less: 17–2, 18–0, 16–2.
- Only 12 of the 41 cn11 F1 failures are the trunk-split plus subclone-merge pattern. The rest are heavily mixed clusters; for example cn11 purity 0.3 seed 202 has oracle group 1 split 201/181 across both clusters.
- The trunk_split metric mostly catches low-read-count tails (40x), as LOG 11:05 already notes, so I don't read it on its own.
- No purity or clone-count cell where F0 beats F1 on count. Where they differ it is always F0 under-splitting. Pure-subclone wins for F0: cn11 purity 0.5 (1 tree), cnloh purity 0.3 and 0.9 (1 each), cnmod purity 0.3 and 0.5 (1 each).
- 5-clone trees: F1 gets the oracle count in 27 / 22 / 32 of 80, but the clusters match the oracle groups in only 9 / 9 / 14 of 80.

**4. Other issues**
- **cnwgd "both fail" is true by construction.** No SNV sits on a single-copy haplotype there, so k_oracle is 0 in all 160 trees and no method can score. F1 always gives 1 cluster; F0 gives about 2. F0 actually finds 6 pure subclones vs F1's 0, and F1m2 finds 12.
- **Ideal phasing.** Every SNV is HP-tagged (snv_hp is never NA), so this is the best case for F1.
- **Low absolute numbers.** Pure subclones found are only 67–74 of 480 for F1. Exact trees (tree_exact) are F1 26 / 20 / 19 vs F0 4 / 9 / 6 out of 160.

**Verdict:** The direction F1 > F0 holds on every measure I checked. But "much more often" is inflated about threefold by count-only scoring. And it cannot be credited to HP alone until PyClone-VI is rerun with `-d binomial` and the same-clusterer total-read control is done.
