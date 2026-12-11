# 子代理原文（verify_2：片段狀態感知分群 E3 結果的獨立驗證，2026-12-11）

## Bottom line
The numbers reproduce exactly, and the mechanism (ceil integer copy number mis-scales SNVs at positions with subclonal LOH) is real. Two parts of the claim do not hold up:
- **Segment states are not needed for the pure-subclone gain.** Keeping mclust2 and only replacing the ceil copy number in the VAF denominator with the exact fractional per-HP mean copy number also gives **24/240** on E3.
- **The gain is not broad across purity.** All of it comes from purity 0.9.

The segment-state model also has an identifiability flaw, and that flaw explains the E1 loss.

## 1. Recount from clusters plus truth
I used the eval_grid.py definition: found means ≥50% of the clone's SNVs fall in one cluster that no other clone owns; pure means found and purity ≥ 0.7.
- E3, all 240 subclones: **F1m2 4, F1m4 24, F0m4 4.** For reference, F1 (haploclone's own HP pre-clustering) gives 19 and F0m2 gives 2.
- Seed halves: F1m2 1 / 3, F1m4 11 / 13, as claimed.
- Scoring straight from the cluster files gave 0 mismatches against `score.tsv`, for every feature in E3 and E1. Trunk_split counts also match.
- Caveat: eval_grid scores purity on the MAP tree's clone_id, but the run/ directories were deleted, so I could only check from the cluster files.

## 2. Truth leakage
- **seg_phi is clean.** It is the tumour-cell fraction of state b, normalised over tumour clones only, so it does not depend on purity: 0.3 = C1-only 0.1 + C4 0.2, and 0.2 = C4. It is exact truth with no estimation noise, and it carries no clone label.
- **Segments are few, not per-SNV.** E3 has 3 distinct (a, b, phi) states per tree:
  - neutral (1,1), about 760–800 SNVs;
  - (0,2)|(1,1)@0.3, 76–100 SNVs;
  - (1,1)|(2,0)@0.2, 89–100 SNVs.

  E1 and E2 have 2 states. Random trees (subloh, submod at p0.9) have 16–36 states, some with only 1–8 SNVs. So seg_phi is not finer than a segment-level estimate, but it is noise-free, whereas a real caller would estimate it with error.
- **Simulator artefact, found in every config.** Subclonal copy-number segments (phi > 0) contain **zero trunk SNVs**. Examples: E3 0/76–100; subloh/submod 0 in every phi>0 state, while clonal states contain trunk SNVs. The cause is diplosim's CONIPHER constant-multiplicity rule (`diplosim/src/evolution.rs` `design_picks` line ~77 and `prevent_subclonal_cnas`): a subclone's copy-number event only takes positions whose SNV is subclonal and not on an ancestor's branch.
  - Consequences: mclust4's case (iii), "SNV ancestral to the event", never occurs in the data, and the test is easier than real tumours, where truncal SNVs sit inside subclonal LOH. This is not something the clusterer itself leaks, and it affects F1m2 and F1m4 equally.
- **Mechanism checked on observed VAFs** (E3, p0.9, mean on the SNV's HP):
  - C4 SNVs on HP1 inside C2's cnLOH_A: 0.506. Expected t·0.2/(t·0.3+0.1) = 0.486, but ceil copy number 1 makes F1m2 read this as CCF of about 0.56.
  - C2 SNVs on HP2 inside C4's LOH: 0.769, which F1m2 reads as CCF of about 0.85.

## Alternative fix I tested
`mclust2f.py` is mclust2 with an exact fractional mean copy number in the denominator, no segment states. Results are scored from clusters:

| design | F1m2 | **F1m2f** | F1m4 |
|---|---|---|---|
| E3 | 4 | **24** (seed halves 12 / 12) | 24 |
| E1 | 15 | **20** | 8 |
| E2 | 15 | **23** | 23 |
| E0 | 23 | 23 | 23 |

So the pure-subclone gain comes from the correct denominator alone. Where F1m4 does add something is the clone count: count right on E3 is F1m4 19/80 vs F1m2f 7 and F1m2 2.

## 3. By purity
- E3 F1m4: pure counts are 0 / 0 / 0 / 24 at purity 0.3 / 0.5 / 0.7 / 0.9. F1m2 is 0 / 0 / 0 / 4.
- At p0.9 the gain is consistent: 19 of 20 trees have at least one pure subclone (vs 4 of 20 for F1m2), mostly C2 (18). C3 and C4 stay merged in most trees.
- At purity ≤ 0.7 nothing changes.
- F0m4 (no HP) under-clusters everywhere (mean k_pre 1.0–2.75). Its gap to F1m4 also appears in E0, where there are no copy-number events (10 vs 23), so that comparison is a general HP effect, not one specific to LOH.

## 4. Trunk splits and tree_exact
- Trunk splits rise from 25 to 58, but almost all of the increase is at p0.5 (1 → 19) and p0.7 (4 → 16), where neither method finds any pure subclone. At p0.9 it is 0 → 3. So the splits do not cancel the gain, but they are a real regression at mid purity.
- **tree_exact on E3: F1m2 0, F1m4 3, F1 3.** F1m4 beats F1m2 but does not beat haploclone's default F1.
- count_ok: F1m2 2, F1m4 19, F1 15.

## 5. Why E1 gets worse (15 → 8)
- **Identifiability flaw in mclust4.** Case (iii) with m_a=1, m_b=0 at CCF φ gives p = t(φ−φ_s)/D, which is exactly case (ii) with m=1 at CCF φ−φ_s. So the trunk (φ=1) can absorb every SNV from the clone carrying state a, the clone whose CCF is 1−φ_s. In E1 and E3 that clone is C2 (CCF 0.7 = 1 − 0.3).
- The m_b=0 option is not physically possible here (b is the ancestral (1,1) state), but the code allows m_b from 0 to b.
- Effect: in E1 at p0.9, F1m4 puts 85–105 C2 SNVs per tree into the trunk cluster, vs 35–71 for F1m2f. C2's main cluster then falls below 50% of its SNVs, so C2 is no longer "found". The same leak shows in E3 (964 of 1589 C2 SNVs in copy-number segments land outside C2's cluster).
- **Second limit:** subclonal clusters are restricted to m=1. C2 SNVs that arose before their own event have m=2 (observed mean VAF 0.573, between the m=1 value 0.386 and the m=2 value 0.773), and these cannot be placed in C2's cluster.

## 6. Verdict on each part
| part of the claim | verdict |
|---|---|
| 4 → 24 vs F1m2 | Reproduced exactly. All of it at purity 0.9. |
| 4 → 24 vs F0m4 | Reproduced, but F0m4 is a weak comparator and the HP effect is not LOH-specific (E0: 10 vs 23). |
| Seed halves 1→11, 3→13 | Reproduced. |
| Mechanism: ceil copy number mis-scales SNVs | Confirmed. |
| Fix: segment states (a, b, phi_s) | **Not supported.** A fractional mean copy number alone gives the same 24 and is better on E1 (20 vs 8). Segment states help only the clone count (19 vs 7). |

Additional caveats:
- seg_* is exact truth with no estimation noise.
- Because of the simulator rule above, subclonal segments contain no truncal SNVs, so case (iii) is never tested.
- mclust4 has the trunk-absorption loophole (m_b=0); restricting m_b to ≥ 1 when b has no loss on that HP is the obvious fix.

Files are in /bip8_disk/boyu114/main_work/autoexp/20261211b/verify_2/work/:
- mclust2f.py — the fractional-mean-CN variant
- runf.sh — runner for the 320 clustering runs (job log /bip8_disk/boyu114/main_work/autoexp/20261211b/jobs/verify2_m2f.log)
- score_f.py — scores the variant against F1m2 and F1m4
- recount.py — recount from clusters
- leak.py — segment-state checks
- out/<E>_p<p>/clusters_s<seed>.tsv — the 320 variant cluster files
- e3_detail.txt — per-tree detail for E3 F1m4

Code references: /bip8_disk/boyu114/main_work/autoexp/20261211b/mclust4.py (case (iii) m_b range) and /bip8_disk/boyu114/main_work/diplosim/src/evolution.rs (`design_picks`).
