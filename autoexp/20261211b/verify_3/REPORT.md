# 子代理原文（verify_3：共現分群 FC 的獨立驗證，2026-12-11）

## Verdict

The reported numbers reproduce exactly, and I found no truth leakage. But the main WGD claim is **overstated**: almost all of FC's count_ok and tree_exact gain under WGD comes from cancellation. Typically a real subclone is merged into the trunk cluster and a tiny junk cluster brings the count back up. Under a strict one-to-one recovery check, FC's WGD advantage disappears. The cn11 claim is **confirmed as worded (oracle_ok, tree_exact counts)**, but FC does not recover more pure subclones there either.

Everything below was recomputed from score.tsv and clusters plus truth. Scratch scripts and the per-tree table (3840 rows) are in `/bip8_disk/boyu114/main_work/autoexp/20261211b/verify_3/work/` (`recompute.py`, `an2.py`–`an5.py`, `all.tsv`).

### 1. Numbers, pairing and md5: confirmed
- **Rescoring with the frozen `score_clusters.score`** gives the same k_pre, count_ok and detect_ok as score.tsv for every tree. My own trunk_split recomputation also matches every tree (37 NA rows are failed seeds).
- **Number of clusters:** the raw count of distinct cluster_ids always equals k_pre.
- **md5:** data.tsv, data_hp.tsv and truth.tsv are byte-identical across base, d11, d21 and d42 for all 480 (scenario, purity, offset, seed) keys. FC and the baselines therefore pair the same seeds on the same data.
- **Pooled WGD at D = 42** (353 paired trees, 177 three-clone and 176 five-clone):
  - FC: count_ok 28, detect_ok 53, tree_exact 14, trunk_split 88, pure 53.
  - F1m2: 3, 30, 1, 71, 52.
  - F1: 12, 20, 7, 47, 19.
  - McNemar FC vs F1m2: count_ok 25 vs 0 (p = 6e-8), tree_exact 13 vs 0 (p = 2.4e-4), detect_ok 32 vs 9 (p = 4.3e-4).
  - D = 11 and D = 21 also match the report. D = 11 has 356 paired trees, so "about 353" is right.
- **Freeze timing:** the cooc.py sha256 matches `FROZEN_sha256.txt`. The file mtime is 15:06:10 and the first held-out cluster file is 15:06:51.
- **Reproducibility:** I re-ran cooc.py on cnwgdL p0.9 o200 seed 204 at D = 42 and got byte-identical clusters.

### 2. Leakage: none found
- cooc.py opens only `data_hp.tsv` and `pairs.tsv`. It never touches truth.tsv, truth_tree.tsv or segments.tsv, and it does not use `segment_id`.
  - Caveat: `segment_id` is built from truth genotypes in `convert2.py`, but FC does not use it.
- pairs.tsv has only `mutation_i, mutation_j, hap, n11, n10, n01, n00`, with no clone labels.
  - diplosim (`diplosim/src/pairs.rs`) emits every same-HP pair within read length, with no selection by clone.
  - Pairs mix same-clone and different-clone SNVs. Same-clone pairs: 5980 observed vs 6046 expected under random placement, over 20 trees. So positions do not cluster by clone.
  - `hap` is the true allele, but phasing is perfect, so it equals the observed `snv_hp`.
- The idealisations FC shares with the baselines are true purity and truth-derived integer cn_hp (ceil of the mean CN). These are not FC-specific.
- **Model–simulator match (not leakage, but it favours FC):** diplosim's `--pair-copy-reads` copy-anchor read model is structurally the same generative story as FC's pair likelihood.

### 3. Cancellation: this is the main problem
- **All 28 of FC's count_ok trees at D = 42 are 3-clone trees.** None of the 176 five-clone trees gets the right count.
- **Only 5 of the 28 have a one-to-one mapping** between true clones and clusters (by majority, both ways).
- **In the other 23,** a true subclone sits mostly in the trunk cluster, usually the high-CCF one, and the third cluster is small or mixed. Examples:
  - subwgd p0.9 o300 seed 309: all 320 + 79 subclone SNVs are in cluster 0 with the trunk; the other clusters hold 1 and 3 SNVs. It still scores count_ok = 1 and tree_exact = 1.
  - cnwgdL p0.9 o200 seed 204: the CCF 0.90 subclone is 283/296 in the trunk cluster; its own cluster holds 11 SNVs.
- **Of the 28, 27 have a trunk split or a merged true clone** (6 trunk splits, 23 merges), and 15 have 0 pure subclones on the MAP tree.
- **tree_exact is lenient.** It skips cluster pairs with the same majority clone, so a 1-SNV cluster counts as "recovering" a clone. 12 of FC's 14 exact trees are not one-to-one.
- **Strict recovery, WGD D = 42** (one-to-one mapping plus count_ok):

  | | count_ok + one-to-one | tree_exact + one-to-one |
  |---|---|---|
  | FC | 5 | 2 |
  | F1m2 | 2 | 1 |
  | F1 | 2 | 0 |
  | F0b | 0 | 0 |

  - FC vs F1m2: 3 vs 0 (p = 0.25) and 1 vs 0 (p = 1).
  - At D = 21: FC 4 and 1, F1m2 2 and 1.
  - Pure subclones: FC 53 vs F1m2 52.

So FC under-splits like the baselines. Its extra splits mostly add small fragments that happen to make the count right.

### 4. Robustness by block and scenario
- **The gain under the lenient metric is not seed-driven.**
  - o200: count_ok 14 vs 1, McNemar 13 vs 0; tree_exact 7 vs 0.
  - o300: count_ok 14 vs 2, McNemar 12 vs 0; tree_exact 6 vs 0.
  - It is spread over 14 seeds, with at most 4 trees per seed.
- **It is concentrated at purity 0.9 and 0.7:**

  | | FC count / exact | F1m2 count / exact |
  |---|---|---|
  | cnwgdL p0.9 | 10 / 5 | 3 / 1 |
  | cnwgd p0.9 | 7 / 2 | 0 / 0 |
  | cnwgdL p0.7 | 6 / 3 | 0 / 0 |
  | subwgd p0.9 | 2 / 2 | 0 / 0 |
  | p0.5, all scenarios | 1 / 1 in total | 0 / 0 |

- **It is consistent, but in the lenient metric only.** By the strict check above, it does not survive.

### 5. cn11 (120 trees, D = 21): recomputed exactly
- **Overall:**
  - FC: oracle_ok 73, tree_exact 26, count_ok 38, detect_ok 70, over 12, trunk_split 26, pure 60.
  - F1: 59, 20, 31, 57, 12, 42, 61.
- **Paired FC vs F1:**

  | Measure | FC better / F1 better | p |
  |---|---|---|
  | oracle_ok | 27 vs 13 | 0.038 |
  | detect_ok | 24 vs 11 | 0.041 |
  | count_ok | 13 vs 6 | 0.17 |
  | tree_exact | 11 vs 5 | 0.21, not significant |
  | pure subclones (sign test) | 8 vs 10 | 0.81, no gain |

- **Where FC is clearly better:** fewer trunk splits (0 vs 16 trees, p = 3e-5).
- **Over-splitting:** no worse than F1 (12 vs 12 trees, 6 vs 6 discordant). Relative to k_oracle, FC over-shoots in 5 trees vs 2 for F1. FC over-splits much more than F1m2 (10 vs 0, p = 0.002).
- **Strict one-to-one:**
  - count_ok + one-to-one: FC 15, F1 13 (3 vs 1).
  - tree_exact + one-to-one: FC 9, F1 10 (1 vs 2).
- **By purity and block** (oracle_ok, FC vs F1): FC leads in 4 of 6 cells; p0.5 o300 is 8 vs 9 and p0.7 o200 is tied at 11.

### Overall verdict
- **Claim 1: overstated.** The numbers (28 and 14 vs 3 and 1, McNemar 25 vs 0, p = 6e-8) are reproduced exactly, with correct pairing and identical data. But 23 of the 28 count_ok trees and 12 of the 14 tree_exact trees are not one-to-one recoveries. With strict recovery the result is FC 5 and 2 vs F1m2 2 and 1, not significant, and pure subclones are unchanged (53 vs 52). The report's cancellation check (6/28 with trunk split) missed the dominant failure: a subclone merged into the trunk plus a tiny cluster. Every count_ok tree is a 3-clone tree.
- **Claim 2: confirmed as stated, but narrow.** oracle_ok 73 vs 59 (p = 0.038) and tree_exact 26 vs 20 are correct. The tree_exact difference is not significant (11 vs 5, p = 0.21). There is no gain in pure subclones (60 vs 61) or strict recovery (9 vs 10). The real advantage is fewer trunk splits. FC does not over-split more than F1, though it does more than F1m2.
