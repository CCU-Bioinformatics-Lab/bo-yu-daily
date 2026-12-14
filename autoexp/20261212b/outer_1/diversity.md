# 子代理原文（外圈 1：依機制分群）
I sorted the 9 named entries (M1, G1, M2, M2b, V1, M3, M4, M5, X1) into 5 mechanism groups. The log also records three unnamed checks: the 22:25 ρ check, the M4 read-error and alt ≥ 2 checks, and the M4 holdouts.
1. Co-occurrence pairs used in inference: G1, M4, M5 (and the M4 validations).
2. Clustering limits measured with true values: M1, M2, M2b.
3. Preclustering knobs, VAF and HP only: M3 (and the ρ check).
4. Is the evaluation itself valid: V1 (alt ≥ 2 callable version).
5. Search for other per-SNV signals: X1.
The largest group has 3 of 9 attempts, about 33%. Groups 1 and 2 tie for that.
- Group 1 mechanism: reads that carry several SNVs at once, used as evidence.
- Group 2 mechanism: upper bounds on VAF+HP clustering, using true clusters or true parameters.
Diagnostics or oracles, not methods: M1, M2, M2b, V1, X1 and the ρ check. G1 changes the simulated data (read length, SNV density, depth), not the inference. Only M3, M4 and M5 change how inference is done, and the log marks only M4 as passing its final holdout test.
