# 子代理原文（外圈 2 方向 subagent，2026-12-11 19:3x）

## Recommendation: change representation (candidate B)

I ran some quick checks on existing data in `/bip8_disk/boyu114/autoexp_20261211b_data/`. They point to a model problem behind surprise 9, not a lack of depth.

**What the checks showed (t11/E5 = clonal WGD design, E0 = no CN)**
- **Per-haplotype VAF (hVAF), per clone, at 200×, purity 0.7, about 100 reads per haplotype:**
  - Trunk: 0.82 when it has 2 copies (multiplicity m=2), 0.41 when m=1.
  - Clone 2: 0.29 (sd 0.05). Clone 3: 0.15 (sd 0.04). Clone 4: 0.08 (sd 0.03).
  - Clone 2 vs clone 3 is about 3 sd apart; clone 3 vs clone 4 is about 2 sd.
  - E0 at 200× has gaps of 0.25 and 0.10 at sd 0.04 (about 6 and 2.5 sd) and gets 175/180.
  - So WGD halves the hVAF gaps, but at 200× that does not explain 40/180.
- **What HP + segment-state clustering (F1m7) actually outputs at E5 c200, seeds 101–105:**
  - Every seed gives about 3 clusters for 4 clones.
  - The cluster holding clone 2 also holds clones 3 and 4: s101 has {c2 164, c3 102, c4 22}.
  - The cluster holding clone 4 also holds clone 3: s101 has {c3 48, c4 128}.
  - The trunk cluster takes in 35–48 clone-2 SNVs.
  - Over 20 seeds: clone 3 is absorbed into clone 2's cluster 17/20; clone 4 is pure 16/20.
- **This fits multiplicity aliasing.** mclust7 lets subclonal SNVs have m up to 2. Then:
  - a CCF 0.35 cluster (clone 3) at m=2 sits at hVAF ≈0.29, which is clone 2;
  - a CCF 0.2 cluster (clone 4) at m=2 sits at ≈0.165, which is clone 3.
  - Neighbouring clones collapse together.
- **Other clusterers at E5 c200:**
  - Total reads, haploclone default (F0b): all three subclones merge, 17/20.
  - Total reads + mclust7 (F0m7): clone 2 is absorbed by the trunk 11/20.

## Hypothesis cards

**B. Subclonal multiplicity capped at 1 after clonal WGD (change representation) — recommended**
- **Rule.** Subclonal SNVs get m=1. m=2 is allowed only where the segment has a subclonal gain (seg_phi>0 with a gained state; about 23% of SNVs in E5). This is one rule from biology, set once and not tuned afterwards.
- **Expected effect** (E5 trees, HP + mclust7):
  - Pure subclones at 200× go from 40/180 to ≥120/180.
  - Strict one-to-one trees at 200× go from 0/60 to ≥15/60.
  - At 100×, a clear rise.
  - At 40×, small gain only: trunk m=1 (0.41) vs clone 2 (0.29) at sd 0.10 is still at the information limit.
- **Alternative explanations:**
  - Underfitting K from model selection (BIC), not aliasing. Check: the number of clusters stays at 3 under the cap.
  - The 23% of SNVs in subclonal-CN segments are mis-scaled (the surprise-5 mechanism).
  - The 35–48 clone-2 SNVs in the trunk cluster come from m=2 trunk / subclonal-gain SNVs, not from the cap.
- **Abandon if:**
  - pure at 200× stays <100/180, or strict one-to-one is still 0/60; or
  - the cap costs more than 5 pure subclones on regression sets E0 c200 or the surprise-5 LOH design.
- **Parameter range:** E5, c40/c100/c200, purity 0.5/0.7/0.9, 20 seeds each (= /180 per depth). Regression check: E0 c200 and the D-series LOH design.
- **Probe, about 30 min:**
  1. Copy mclust7 to an mclust7-m1 variant (clusterer only, haploclone untouched).
  2. Rerun on the existing `t11/E5_*/in/in*`: 9 configs × 20 = 180 jobs in parallel on 112 cores.
  3. Feed the clusters to haploclone run-only and score with the same score.tsv.
  4. Cross-tabulate the clusters against truth as above, to confirm c2/c3 separate.

**A. WGD as an information-limit shift (deepen)**
- **Hypothesis.** hVAF compression makes WGD at depth D behave like no-WGD at roughly D/4. That would make surprise 9 a depth issue, with HP worth more under WGD (already 1 → 40/180).
- **Expected effect.** E5 pure at 400×/800× rises toward E0 at 100×/200×. The E5 c200 HP result should match E0 at about 50×.
- **Alternative explanation.** If E5 stays flat while depth grows, the cause is the model (that is, B).
- **Abandon if** E5 c800 pure is below 2× E5 c200.
- **Range:** E5 c400/c800 at p0.7, 20 seeds. Compare with existing E0 c40/c100/c200.
- **Probe, about 35 min:** quick re-simulation with the existing design binary (`bin/diplosim_design`), then F0b/F0m7/F1m7, then a table of pure subclones against the gap-to-sd ratio.

**C. Same-read pairs as a CCF estimate that ignores copy number (adjacent problem; long-read specific)**
- **Check I ran** on `grid/cooc_cnwgd_p0.7_d21_o100/o200`:
  - The ratio n11/(n11+n10), for a trunk partner A and a subclonal SNV B, estimates B's CCF. It needs no purity and no copy number.
  - Raw, it is biased by −0.22 (sd 0.22). Splitting by A's multiplicity (hVAF > 0.6 → ×2) removes the bias:
    - m=1 partner: bias 0.00, sd 0.17 (n≈260).
    - m=2 partner: bias +0.03, sd 0.24–0.26 (n≈820).
    - hVAF-based CCF on the same SNVs: sd 0.23.
  - Only about 1300 of 8000 subclonal SNVs have any trunk partner, so coverage is about 16% at d21.
- **Hypothesis.** A multiplicity-aware pair term lifts pure subclones in clonal-WGD trees where VAF is compressed.
- **Expected effect.** Small, at most +10/180, given surprise 8.
- **Abandon if** F-pair minus F1m7 is less than +5 pure at d42.
- **Probe.** Add the corrected ratio to the FC pair likelihood. Run on the existing `grid/cooc_cnwgd_*` (d21/d42, purity 0.5/0.7/0.9) against F1m2 on the same seeds.
- **Low expected yield.** E5 sims have no pairs.tsv, so testing on the designed tree needs a re-simulation.

## Choice
Run **B** first: it is the cheapest, uses existing inputs only, and is directly suggested by the cluster cross-tabulation. If it hits the abandon condition, run **A** in the remaining time to decide whether the cause is information or the model. Leave **C** as a write-up note only: the pair estimator is unbiased once partner multiplicity is accounted for, but it covers only about 16% of subclonal SNVs.
