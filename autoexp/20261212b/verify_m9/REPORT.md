# 子代理原文（M9 獨立驗證，2026-12-13 02:5x）

**Verdict: partially confirmed.** The numbers reproduce exactly and I found no leakage. But the score doesn't support saying ps reconstructs 5-clone trees better: a trivial rule that ignores reads beats ps by a wide margin.

**1. Recomputed numbers** (my own scorer, majority of 3 haploclone seeds)
- hpp scores 12/100, ps scores 35/100. Discordant pairs are 26:3, exact McNemar p = 1.5e-5. All three match the claim.
- Scoring ps/clusters.tsv directly, without haploclone, also gives 35. So haploclone adds nothing to the ps score.
- orp (the true clusters) scores 96 with my scorer, but `k5/score_hold.txt` reports 75. The other "o2o" metric differs the same way: 100 with mine, 79 in that file. So the original scorer differs from the written rule somewhere. hpp and ps agree exactly either way.

**2. Leakage: none found.**
- `pairsplit_k7.py`, `pairassign.py` and `run_ps_hold.sh` read only data_hp, pairs and the hpp precluster file. None of them reads truth files or the true clone count.
- KMAX is a fixed 7 (raised from 5 for the 5-clone setting). That's knowing the regime, not reading truth.
- The holdout truth files are timestamped 02:13:08, the same second as the PROTOCOL addendum commit (1b5861fd). The ps clusters came at 02:17–02:18 and score_hold.txt at 02:34.
- Earlier holdouts used seeds 401–700 and tuning used 601–650, so no overlap. The only earlier use of seed 701 I found is in an unrelated 2026-12-11c run with different settings.

**3. Weaknesses of the score**
- ps's cluster counts (K): K=3 in 8, K=4 in 46, K=5 in 36, K=6 in 9, K=7 in 1. Over-splitting (K > 5) happens in 10%.
- In 18 of ps's 36 K=5 tumours, the majority mapping from its clusters to true clones is not one-to-one. Overall ps has a one-to-one mapping in 18/100, hpp in 5/100.
- Trivial rules that always output K=5, scored the same way:

| Rule | Score | vs ps | One-to-one mapping |
|---|---|---|---|
| Split the largest non-trunk hpp cluster at its median VAF until K=5 | 79 | 50:6, p = 1e-9 | 6/100 |
| 1-D k-means on VAF, K=5 | 72 | 49:12, p = 2e-6 | 2/100 |
| Global VAF quintiles | 27 | 21:29, p = 0.32 (not different) | 0/100 |

The compatible-set score mostly rewards getting K = 5: with five clusters of plausible CCF, the true shape is usually in the compatible set. ps's real but modest gain shows up as one-to-one mapping going from 5 to 18.

Scorer and runner are in /bip8_disk/boyu114/autoexp_20261212b_data/verify_m9/work/ (score.py, run.py).
