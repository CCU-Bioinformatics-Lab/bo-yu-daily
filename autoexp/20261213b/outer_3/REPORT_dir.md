（子代理原文，外圈 3 方向提案；英文原文要點）
Action: adjacent problem — clean what goes into the tree before inference.
C1 per-SNV false-positive score from alignment features (MAPQ, mismatches, supplementary/clipped, start spread of alt vs ref reads; logistic model trained once on simulated FPs). Test: AUC on simulated runs with real FP profile. Abandon if AUC < 0.8 or dropping top 15% leaves exact trees unchanged (±2/120).
C2 count local haplotypes to flag collapsed paralogs (≥3 germline-like haplotypes in a 36 kb window, or het allele ratios far from 0.5). Test on HG008: do flagged windows contain called SNVs absent from all 119 single-cell VCFs? Abandon if < 40% of likely FPs flagged or > 5% of cell-supported SNVs flagged.
C3 mask unreliable alt observations (low BQ, homopolymers) instead of re-weighting. Test: HG008 trunk vs 0.97-clone VAF gap before/after masking vs masked-depth SE. Abandon if gap ≤ 2 SE after masking or masking removes > 30% depth.
Order: 1 and 2 together; 3 if HG008 calibration is the priority.
