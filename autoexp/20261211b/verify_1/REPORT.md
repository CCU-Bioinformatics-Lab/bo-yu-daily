# 子代理原文（verify_1：T3 short read 對照的獨立驗證，2026-12-11）

## Verification of the T3 claim (100× total counts vs 40× HP, plus partial phasing)

All data are under `/bip8_disk/boyu114/autoexp_20261211b_data/t3/`. My scratch scripts and outputs are in `/bip8_disk/boyu114/main_work/autoexp/20261211b/verify_1/work/`: `agg.tsv` (from `agg.py`), `paired.py`, `srmech.py` and `srmech2.py`. I did not modify any existing file.

**Verdict:**
- The headline numbers are confirmed.
- "HP still helps at equal depth" is overstated.
- The F1sr part is overstated in its numbers and mostly reflects how haploclone handles unphased SNVs, not a property of partial phasing.

### 1. Same truth at 40× and 100×: confirmed
- `truth.tsv` and `truth_tree.tsv` are byte-identical for all 240 seed×config pairs (240/240, `cmp`).
- On 225,180 shared SNVs, copy number, purity and `snv_hp` are identical (0 differ).
- The alt>0 filter keeps 226,775 of 240,000 SNVs at 40× (94.5%) and 233,812 at 100× (97.4%). So 100× sees slightly more low-VAF SNVs, which is a real depth effect.
- `data.tsv` and `data_hp.tsv` have the same rows in all 480 input dirs, so F0b and F1 cluster the same SNVs at a given depth.
- `tools/score_relations.py` does not exist. `eval_grid.py` actually imports `autoexp/20261208b/score_relations.py`, which comes first on its path. This is harmless.

### 2. Pure-subclone recount: confirmed
- I recounted from `clusters_s*.tsv` plus truth using the `eval_grid.py` rules: found means at least 50% of the clone's SNVs are in its majority cluster and that cluster belongs to no other clone; pure means found and purity ≥ 0.7. My counts equal the stored score.tsv sums in all 72 cells.
- `eval_grid` scores purity on the MAP-tree `clone_id`. The `run/` folder holding `map.tsv` was deleted, but the exact match implies no MAP merging changed the partition.
- Totals (F0b at 100× vs F1 at 40×), confirmed:

| Scenario | Pure, F0b 100× | Pure, F1 40× | Denominator |
|---|---|---|---|
| cn11 | 62 | 30 | 240 |
| cnmod | 62 | 38 | 238 at 40× (2 subclones had no observed SNVs), 240 at 100× |
| submod | 48 | 33 | 240 |

- The same ranking holds at other purity thresholds:
  - At 0.6: 68/70/51 vs 32/41/35.
  - At 0.8: 47/58/42 vs 29/30/28.
- **Caveat on the definition:** pure does not penalise over-splitting, except through trunk split.
  - F0b at 100× over-splits in 57 of 240 trees vs 23 of 240 for F1 at 40×.
  - On the stricter exact-tree count (`tree_exact`), the gap shrinks to 21/13/20 vs 12/13/12, and **cnmod is a tie (13 vs 13)**.
  - Paired by seed in cnmod, each method gets exact trees the other misses in 7 seeds.

### 3. Confounds
- **F0b vs F1 differ in more than reads and HP.**
  - F0b clusters with PyClone-VI on total counts. Haploclone then runs on `data.tsv` with `-c` clusters, using the standard total-count emission.
  - F1 uses haploclone's own HP pre-clustering (bootstrap test) and the HP-aware emission on `data_hp.tsv`.
  - So "HP" is mixed up with the clustering algorithm. t3 has no run of the same method without HP.
  - Seeds, clone numbers and haploclone sampler settings are the same (`run_g2.sh`).
- **F1sr unphasing is unbiased by clone.** The `phase_block.py` crc32 choice unphases:
  - F1sr75: 73.1% of trunk SNVs vs 73.3% of subclonal SNVs.
  - F1sr50: 47.9% vs 47.8%.
- **But the haploclone pre-clustering mishandles unphased SNVs.** In binary commit 08a1628, `src/data/precluster.rs`:
  - The mixture is fitted only on phased SNVs, so F1sr75 fits on about 25% of the data and ignores totals.
  - Unphased SNVs are then assigned with copy number `max(cn_hp1+cn_hp2, 2)` and multiplicity m from 1 to 2. In 1+1 regions m=2 is impossible: an SNV sits on one copy.
- **Evidence that this drives the trunk splits:**
  - In F1sr trees with a trunk split, unphased trunk SNVs land outside the main trunk cluster about twice as often as phased ones:
    - F1sr75: 6,933 of 57,446 (12.1%) vs 1,087 of 21,154 (5.1%).
    - F1sr50: 4,532 of 35,960 (12.6%) vs 2,372 of 39,040 (6.1%).
  - In cn11 F1sr75 (all regions 1+1), 61% of the 2,364 misplaced unphased trunk SNVs have total VAF close to the target cluster's haplotype rate (median ratio 0.91). That is the impossible m=2 match.
  - So "partial phasing is worse than none" is largely an artifact of this implementation.
  - The "no phasing" comparator is also a different clusterer (PyClone-VI).

### 4. Breakdowns (pure subclones, F0b 100× vs F1 40×)
- **By purity:**
  - Purity 0.5: 71 of 360 vs 38 of 360.
  - Purity 0.7: 101 of 360 vs 63 of 358.
- **By clone count:**
  - 3 clones: 108 of 240 vs 73 of 240.
  - 5 clones: 64 of 480 vs 28 of 478.
- F0b at 100× leads in all 12 scenario×purity×clone-count cells. It is near-tied in submod 3-clone (11 vs 9 at purity 0.5, 15 vs 14 at purity 0.7).
- Both seed blocks (offsets 100 and 200) agree.
- Per seed, most trees tie. F0b 100× better / worse / tie: cn11 28/2/50, cnmod 21/1/58, submod 17/4/59 (of 80).
- 5-clone exact trees are 1 vs 1 of 240, so the gain there is partial clone recovery, not full trees.

### 5. "HP still helps at equal depth" (F1 vs F0b, both 100×): overstated
- On pure subclones, yes:
  - cn11: 68 vs 62.
  - cnmod: 84 vs 62.
  - submod: 68 vs 48.
  - Per seed it is never worse in cnmod or submod (19/0 and 15/0 seeds better/worse).
- On `tree_exact`, no: 24/13/20 vs 21/13/20, which is 57 vs 54.
- Trunk split is worse with HP: 25/28/25 vs 28/17/11 (78 vs 56 of 240).
- Clustering method is confounded, as in section 3.

### 6. F1sr numbers: overstated
- The claim says trunk split in "44–50 of 80". Actual values:

| Scenario | F1sr75 | F1sr50 | F0b 100× |
|---|---|---|---|
| cn11 | 48 | 50 | 28 |
| cnmod | 44 | 45 | 17 |
| submod | 39 | 30 | 11 |

- So the range is 30–50, not 44–50. The "11–28" for F0b is correct.
- On pure subclones, F1sr50 is roughly equal to F0b: 54 vs 62, 61 vs 62, 48 vs 48.
- On `tree_exact`, F1sr50 ties or beats F0b in cn11 (21 vs 21) and cnmod (16 vs 13). It loses only in submod (12 vs 20).
- "Worse than no phasing" holds clearly only for trunk split and for F1sr75 on pure subclones (45/56/41 vs 62/62/48).

### Overall
- **Confirmed:** 62 vs 30, 62 vs 38 and 48 vs 33; the same truth at both depths; the advantage holds in every cell. Wording should say "out of 238–240".
- **Overstated:**
  - The size of the gap: `tree_exact` is tied in cnmod, and pure ignores over-splitting.
  - "HP helps at equal depth": only on pure, not exact trees, and trunk split is worse.
  - The F1sr trunk-split range (30–50, not 44–50) and "worse than no phasing", which is mainly caused by the pre-clustering's unphased-SNV assignment allowing m=2 in 1+1 regions and fitting on phased SNVs only.
- **Missing control:** HP vs no-HP is confounded with the clustering method throughout t3 (PyClone-VI vs haploclone pre-clustering).
