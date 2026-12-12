# 子代理原文（外圈 2：依機制分群）
I read only LOG.md. Counting M7 as two entries (m7k/m7f keep M4's labels, m7r relabels), there are 10 method attempts in 5 mechanism groups.

| Group | Mechanism | Attempts |
|---|---|---|
| A | Read-pair co-occurrence evidence used to assign each SNV to a cluster | 4: M4 (with its haploclone port), M5, M6, M7 m7k/m7f |
| B | Read-pair evidence summed over cluster labels when scoring trees | 2: restart "ours" (R1), M7 m7r |
| C | More raw data: read length, SNV density and depth (more pairs or depth) | 2: G1, G2 |
| D | Tuning the existing VAF+HP pre-clustering (binomial, BIC, restarts) | 1: M3 |
| E | Clustering model that accounts for the variant caller's cutoff (alt ≥ 2) | 1: B1 |

- Largest group: A, 4/10 (40%). Groups A and B both use read-pair evidence; together they are 6/10 (60%).
- Diagnostics, not methods: M1, M2, M2b, V1, X1, outer_1 cluster-level check, DUMB baseline, seed-stuck checks; validation runs: M4 checks, independent M4 check, seed 4/5 re-run, independent R1 check.
