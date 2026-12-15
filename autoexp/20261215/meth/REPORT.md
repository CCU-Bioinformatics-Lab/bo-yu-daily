（子代理原文，探索線：HG008 子支系獨有甲基化變化，2026-12-15；主代理未改寫）

## Verdict: no child-specific change detected; the test is underpowered for changes below ~0.04

On HG008 bulk long reads, the methylation shift of clade E = {SC14, SC28} is fully explained by what it inherits from its parent clade D = {SC14, SC24, SC28, SC9}. This holds on both PacBio and ONT and for all three CpG sets. With D having only 13–19 SNVs, the test rules out an E-only change larger than about 0.03–0.05 in 5mC fraction (about 0.4 per-SNV SD). Smaller changes cannot be excluded.

New finding: the "E-branch shift" reported in autoexp 20261212 is really a **D-clade shift**. D cells that are not E cells show it too: m2 = +0.043 on PacBio (CI 0.010–0.078) and +0.064 on ONT (CI 0.014–0.117). This shift cannot separate E from D.

## Design used
- **Read haplotype:** the NIST HG008-N phased-het vote from `read_scan_all.py` (MAPQ ≥ 20, at least 2 informative hets, at least 70% agreement).
- **Read methylation:** the fraction of reference CpGs called 5mC with ML ≥ 128. Three versions: all CpGs on the read; solo-WCGW CpGs only (W-CG-W with no other CpG within ±35 bp); CpGs within ±2 kb of the SNV.
- **Per SNV:** h is the majority HP of the alt reads (at least 70%). Δ = mean of the alt reads on h minus the mean of the ref reads on h. Same-haplotype ref reads come from cells without the SNV, so the locus effect cancels.
- **Cell fractions:** for each clade, pooled alt / (alt + same-hap ref) reads. PacBio, CN-clean SNVs: A 0.93, D 0.29, E 0.10.
- **Model:** populations nested as A ⊃ D ⊃ E, with a methylation level m_k per population. If E has no change of its own (m3 = m2), the expected value is **Δ_E,pred = Δ_D·(1−d)/(1−e)**. This prediction does not depend on how methylated the non-D cells are.
- **CI:** 2000 bootstraps over SNVs within each clade; mixing fractions recomputed in every bootstrap.

## Results (main run: CN-clean SNVs, all CpGs)

| Platform | n SNV with Δ (D / E) | alt reads (D / E) | Δ_D | Δ_E observed | Δ_E expected (inheritance only) | Excess, 95% CI | Excess / per-SNV SD(E) |
|---|---|---|---|---|---|---|---|
| PacBio | 13 / 51 | 185 / 243 | 0.043 | 0.035 | 0.034 | +0.001 [−0.030, 0.031] | 0.02 [−0.40, 0.41] |
| ONT | 14 / 54 | 94 / 156 | 0.063 | 0.073 | 0.050 | +0.023 [−0.019, 0.063] | 0.21 [−0.18, 0.59] |

- All SNV classes (D 18–19 SNVs, E 103–107): excess −0.001 [−0.024, 0.021] PacBio, 0.000 [−0.034, 0.035] ONT.
- Solo-WCGW CpGs: leans towards an E-only change, CIs include 0. PacBio clean +0.021 [−0.014, 0.054]; ONT clean +0.034 [−0.025, 0.088].
- ±2 kb window: excess −0.011 to +0.015, every CI includes 0.

## Caveats
- Small parent clade: D has only 13–19 SNVs and dominates the uncertainty. B clade (4 clean SNVs) not used.
- D-not-E cells are not one of the 8 clones: F = {SC24, SC9} almost absent from the bulk (hap-VAF 0.02). Clade C = {2D6, 2E6} shows hap-VAF 0.13 on 11 clean SNVs.
- Truncal SNVs give no usable null (53 truncal sites with same-hap ref reads, likely phasing errors/LOH, Δ 0.055).
- Model assumptions: equal copy number on h across populations; clone labels transferred from p13 clones to the p23 bulk.

## Rerun (from /bip8_disk/boyu114/main_work)
```
AUTOEXP_JOBS=autoexp/20261215/jobs .claude/skills/autoexp/scripts/job run meth_extract -- python3 autoexp/20261215/meth/extract.py autoexp/20261215/eda/snv_table.tsv /bip8_disk/boyu114/autoexp_20261215_data/meth 10 1 PacBio ONT
for p in PacBio ONT; do for m in clean all; do python3 autoexp/20261215/meth/analyze.py /bip8_disk/boyu114/autoexp_20261215_data/meth $p autoexp/20261215/meth/res_${p}_${m}.tsv $m; done; done
```
Per-read tables: /bip8_disk/boyu114/autoexp_20261215_data/meth/{sites.tsv,PacBio.meth.tsv,ONT.meth.tsv}
