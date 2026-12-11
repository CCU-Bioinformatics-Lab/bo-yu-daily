> 子代理原文（方向），主代理 2026-12-11 照原文存檔。

**Pick: change direction.** Surprises 2–5 all point to one refuted assumption: that diplosim's CN data looks like a real tumour. In real data, CN comes in segments, amplification happens in bursts (m=1 or m=c), and SNVs also sit on the minority haplotype. diplosim does none of this. So the current results "F1 worse on cnloh, F1 = 1 cluster on cnwgd" may be simulator artifacts, not facts about the HP features. Before tuning methods any further, check whether the ranking survives under realistic CN.

I only looked at one cnwgd_p0.3 input. data_hp.tsv gives cn_hp1/cn_hp2 per SNV, and the first SNVs are 4+4 with HP2 alt=0. That fits surprise 1: after WGD there are no single-copy haplotype sites.

**Candidate A (main; surprises 2, 4, 5): event-based CN in diplosim behind one flag**
- Change: on a new branch, add one flag (e.g. `--cn-model segmental`, default off). CN events hit genome segments, and every SNV inside a segment shares that history. A gain copies the chosen haplotype in one event, so pre-gain SNVs get m=c and post-gain SNVs get m=1. Under WGD, later losses can leave SNVs on the 1-copy haplotype.
- Expected: realism moves toward real data (adjacent CN-state change <0.05, intermediate m <0.25, 25–40% minority-HP SNVs in 2+1/3+1). On cnmod/cnwgd, F1's right-count rate rises above F0's, because single-copy haplotype sites now exist after WGD.
- Alternative explanation: haploclone takes CN per SNV, so segment contiguity alone may change nothing (except co-occurrence pairs). Any gain would then come only from the multiplicity/minority-HP change.
- Stop: if realism matches but F1 vs F0 count_ok is unchanged (±1/10) on cnmod and cnwgd at p 0.5/0.9 over 10 seeds, the simulator was not the cause. Go back to method questions.
- Parameter range: segment length 5–50 Mb; 1–3 gain events; WGD timing early/late; purity 0.3/0.7.
- 30-min probe (no code): for each scenario, tabulate from truth.tsv + data_hp.tsv the fraction of SNVs on a 1-copy haplotype and the m-distribution, next to the explore_1 real tables. This tells us which of A's three changes actually changes what F1 can fit, and so what to build first.

**Candidate B (surprise 3; change representation): fix or drop co-occurrence under CN**
- Hypothesis: the 25–29% "11+10+01" pair patterns in 2+2 come from modelling each copy independently, which is physically impossible. That noise hurts `--pair-pool` under CN.
- Expected: running haploclone with pair-pool off on cnmod/cnwgd changes count_ok by ≥2/10. If it does, pair evidence is currently harmful under CN.
- Alternative explanation: pair evidence is too sparse at 1,000 SNVs to matter either way.
- Stop: if the |Δcount_ok| ≤1/10 in all CN scenarios, co-occurrence is irrelevant at this scale. Park it.
- Probe: one background job reruns F1 with pair-pool off on cnmod_p0.9 and cnwgd_p0.9, o100, then rescore. Only options change, so haploclone stays unmodified.

**Candidate C (surprise 1; deepen): WGD trunk split is a CCF factor of 2**
- Hypothesis: after normalising by ploidy, pre- and post-WGD trunk SNVs form two clusters with a CCF ratio of exactly 2. That artifact pair swallows the real subclone.
- Expected: merging cluster pairs whose CCF ratio contains 2 within their CIs fixes the trunk without hiding subclones. Fix this rule once from theory, with no threshold tuning.
- Alternative explanation: the subclone sits at CCF ≈0.5, which is genuinely confounded with post-WGD trunk SNVs at m=1. Long reads may then not separate them without multiplicity from same-read phasing.
- Stop: if the subclone is still lost in ≥8/10 seeds after the merge, the confound is real. Report it as a limit.
- Probe: post-process existing F0/F1i cluster outputs on cnwgd (all purities), apply the merge, and rescore against truth_tree.tsv.

**Order:** A's probe first, since it decides whether the current grid's conclusions stand. B's probe can run in parallel as the one background job. C only if A shows WGD sims still have no single-copy sites.
