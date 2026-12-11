> 子代理原文（方向，外圈 2），主代理 2026-12-11 照原文存檔。

**Recommended action: change representation.** Today each SNV is described by its own read counts. Under WGD, symmetric states (2+2, 4+4) leave HP counts with nothing new to say. A post-WGD clonal SNV with m=1 and a subclonal SNV with m=2 at CCF 0.5 give the same VAF on either haplotype. The only long-read signal that can tell them apart is which **copy** the alt sits on, and that shows up in same-read pair patterns (cis / nested / split). Real data already shows these patterns. In pairs_by_state.tsv, split runs 3–10% in 2+0, 3+0 and 2+2 (H1437, H2009), and nested 30–44%. Simulated four-gamete pairs, by contrast, come from an artefact (surprise 3).

**A. Copy-level phasing via co-occurrence makes WGD informative** (surprises 1 and 3, plus WGD failure)
- Expected: on a haplotype with c=2 after WGD:
  - pre-WGD SNV pairs are always together (cis);
  - post-WGD m=1 clonal pairs on different copies show 10+01 with no 11 (split);
  - same-clone subclonal pairs are nested.
  Pre-clustering on the pair pattern plus VAF recovers subclones under WGD clearly above 12/160.
- Alternative explanation: too few SNV pairs share a read at 1000 SNVs, so the gain is density-limited, not information-limited. That would also explain the +3 points from co-occurrence.
- Stop if, with copy-consistent reads, informative pairs cover under 20% of subclonal SNVs at realistic density, or WGD detection stays under 20/160.
- Parameter range: 1k–30k SNVs; read N50 10–30 kb; purity 0.3–0.9; states 2+2, 4+2, 3+1.
- Probe (~30 min, one job): add a default-off diplosim flag that gives each read one copy label, so alts follow copy lineage instead of independent draws per position. Run 20 cnwgdL seeds at 1k and 10k SNVs. Report two things: (i) the cis / nested / split mix against the real table, and (ii) how many subclonal SNVs have at least one informative pair.

**B. Multiplicity prior m ∈ {1, c}** (surprise 4, plus the small WGD EM gain)
- Expected: real data barely uses mid multiplicities (H2009 5+2 major: 0.17/0/0.04/0.06/0.72). Restricting the EM to m ∈ {1, c} cuts the mixture ambiguity in 4+2 and 3+2, and phased CN says which haplotype carries c. Subclone recovery under WGD with a post-WGD loss doubles.
- Alternative explanation: the mid-m mass in the sim (4+2: 0.31/0.19/0.03/0.18) is the main confounder. Fixing the simulator alone would then help total-read methods just as much, leaving no HP-specific gain.
- Stop if the HP-EM vs PyClone-VI difference under m ∈ {1, c} data is under 5 trees per 160.
- Parameter range: WGD-plus-loss fraction 0–30%; purity 0.3–0.9.
- Probe: add a default-off diplosim option that draws m from {1, c} with the real ratio. Run 40 seeds of cnwgdL and cnwgdL-loss. Run the existing EM with and without the restriction, and PyClone-VI.

**C. Deepen: why did co-occurrence add only ~3 points?** (current result)
- Expected: the tree search sees very few read-sharing pairs. With 2–3 clusters, cluster relations are mostly settled by CCF alone.
- Alternative explanation: pairs are plentiful but carry the artefactual four-gamete pattern, which adds noise.
- Stop: decide on reading the pair-count histogram. If pairs per cluster pair are fewer than 5, drop co-occurrence for 2–3-clone trees and test only on 5-clone trees.
- Probe: from the existing gridF runs, count read-sharing pairs per true cluster pair, split by state and by whether the relation was right. No new simulation is needed, so this is cheapest.

**Pick:** A, with C's pair count as its first gate. It is the only candidate that tests a long-read feature other than HP counts and addresses WGD directly. B is a fallback that fixes simulator realism.

**Note:** data_hp.tsv has no positions, so pair density (A, C) can't be checked from it. Pair counts need data.tsv or diplosim's read output.
