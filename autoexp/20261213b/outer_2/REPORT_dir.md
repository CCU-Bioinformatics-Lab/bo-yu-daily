（子代理原文，外圈 2 方向提案；英文原文要點）

Action: change direction. Per-SNV assignment is at its ceiling; the pair-likelihood route is excluded → go after error sources outside it.
C1. Score against the identifiability ceiling and return a set of trees (adjacent problem; findings 1, 3): output every tree the data cannot tell apart; report containment and set size, and exact accuracy on the identifiable subset. Cheap test: split the current method's exact hits into identifiable vs not. Abandon if accuracy on identifiable trees is already ≥ 90%.
C2. Tree search that can drop one cluster as an artefact (finding 4; real false positives cut correct trees 18→7/120): allow the solver to label at most one cluster as junk when keeping it breaks the sum rule/nesting, fixed cost from the measured 15% rate. Cheap test: oracle FP removal vs current method in simulation with injected FPs; abandon if the oracle gains < ~4/120 or the drop rule removes real clusters as often as junk.
C3. Prior on tree shape from mutation counts (change representation; finding 3 leftovers): use SNVs per cluster as a branch-length signal (+ VAF tail shape); a growth model gives tied trees prior weights. Cheap test: on simulator truth, does mutation count or CCF predict sibling vs child in the failed cases (logistic fit, AUC)? Abandon if AUC < 0.6 or HG008's 8-clone tree contradicts the model.
Order: C1, then C2, then C3.
