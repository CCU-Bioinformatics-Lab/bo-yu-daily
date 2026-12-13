（子代理原文，外圈 1 方向提案；英文原文摘錄全文要點）

Chosen action: deepen the clustering failures (surprise 1, 19 of 25 failures). None of the three candidates uses read pairs to split or reassign SNVs, and none uses methylation.
Main point: per-SNV assignment is limited by VAF information; deciding how many clusters there are should not be. Two clones 0.07 apart, ~200 SNVs each at ~20×/HP: per-SNV VAF SD ~0.08, SE of each clone mean ~0.006 → means ~10 SE apart. The 10 merged trees may come from how K is chosen.

C1: choose K with a parametric bootstrap on event-collapsed units (surprises 1, 3). Collapse each 1 kb same-HP multi-SNV event into one unit (union of spanning reads); choose K by a likelihood-ratio test K vs K+1 calibrated by simulated binomial data from the fitted K model (replaces the model-selection criterion, not a new threshold). Expected: the 10 merged trees. Cheap test: fit K and K+1 (K+1 started from the true split), 200 bootstrap replicates under K. Abandon if < 3 of 10 show significant K+1.

C2: oracle ceiling for SNV assignment (surprise 1, misassignment). Give true K, CCFs and tree; assign each SNV by Bayes MAP; count exact trees; then with the existing pair term in MCMC only. Abandon misassignment work if the oracle fails on ≥ 7 of 9.

C3: measure pair noise from same-event clusters, then model it (surprises 2, 3). SNVs in one 1 kb same-HP event are same clone → their discordant-read rate measures ε per platform without truth; put ε into the pair likelihood as a fixed measured rate. Cheap test: ε per HG008 platform from same-event pairs vs known 2.6% / 3.5% / 0.26%; run 50 trees at 36 kb with 2.6% injected noise, ε=0 model vs measured-ε model on ordering failures. Abandon if ε is > 2× off, or ordering failures stay ≤ 3/50 with the ε=0 model.

Order: C2 first, C1 in parallel, C3 before any real-data claim.
