# 子代理原文（探索線 X1，2026-12-12 22:5x）

I compared haploclone seed-1 results (hpp/h1) with the truth on all 50 seeds (c20d5, 1000 SNVs per seed). Scratch files are in /bip8_disk/boyu114/autoexp_20261212b_data/explore/work/ (snv.tsv, seeds.tsv, pairs.txt, within.txt, topo_*.txt).

**Per-SNV columns other than VAF carry no signal (real negative result).** I compared 2458 wrongly assigned subclone SNVs with the correctly assigned SNVs in the same predicted clusters:
- Depth, other-haplotype depth, haplotype imbalance, position, chromosome, nearest-neighbour distance, number of pairs and HP side all give AUC 0.45–0.51.
- Own-haplotype depth is slightly lower in wrong SNVs (AUC 0.45). That is the expected precision effect, which the binomial already models.
- Clone labels show no runs along the genome or along VAR_POS (adjacent same-clone rate equals the shuffled rate in every seed).

**Simulator artefacts (would not exist in real data):**
- 1828 SNVs have zero alt reads but are still in the input, 1040 of them from clones with CCF < 0.05. Seeds 36 (CCF 0.002, 193/203 zero-alt), 41 (0.000, 94/94) and 42 (0.010) count as failures, but in real data these clones would never be called.
- Phasing is perfect: allele A is always HP1, there are 0 unphased reads, and 0 alt reads sit on the wrong haplotype.
- Reads are noise-free, so one discordant read is proof. Discordant pairs are never same-clone (0/1041 same-clone pairs are discordant), and 0/95 sibling pairs have n11 > 0.
- The trunk always has 500 SNVs, subclone SNV counts are arbitrary (seed 8 has a 1-SNV clone), and the genome is compressed (max position 17 Mb).

**Real signal not used: read pairs as SNV-level evidence during pre-clustering.** Today pairs only score cluster-level topology.
1. **Wrong SNVs erase or reverse the topology evidence.** With true memberships, the pooled pair score favours branching in seeds 5, 7, 9, 12 and 75, yet all five come out linear. Two causes:
   - With predicted clusters, the co-occurrence between subclusters in 5, 19 and 75 comes only from wrong SNVs. In seed 5 the n11 > 0 includes a pair of two true-clone-3 SNVs split across clusters, n = [5,0,0,6].
   - In 9 and 12 the sibling-proof pairs disappear because their SNVs were moved into the wrong cluster.
2. **Discordant reads inside one cluster flag that the cluster mixes clones.**
   - 11 of 17 mixed clusters contain at least one discordant within-cluster pair.
   - It fires in merged (too few clusters) seeds 4, 10, 25 and 28 (and 41, an artefact case). It misses 8, 24 (CCF 0.944 vs 0.920), 34 and 60.
3. **Witness pair precision:** must-link (n10 = n01 = 0, n11 ≥ 2) is the same clone 817/900 times (91%). Cannot-link (any discordant read) is 100%, but only because the reads are noise-free. These witnesses touch only 202 of the 2458 wrong SNVs.
4. **Negative:** replacing the Beta(1,1) pair marginal with a multinomial tied to the cluster CCFs, including n00, changed no topology call (branching 11/16, linear 17/17).

**Candidate A: pre-clustering with read-pair constraints** (binomial mixture plus must-link/cannot-link penalties, before the sampler).
- Expected: fixes topology in 5, 19 and 75, and possibly 9 and 12.
- Alternative explanation: gains come from noise-free certainty that real data lacks.
- Stop if: with a 1% read error injected, fewer than 2 extra exact trees out of 50, or any currently passing seed breaks.
- Caution: the caller should judge whether this counts as excluded item 1. It sits in pre-clustering, not the sampler, but it is still pairs moving SNVs between clusters.

**Candidate B: discordance test for merged clusters** (expected discordant reads given the read error rate; split the cluster when it is exceeded).
- Expected: fixes cluster count in 2–4 of the 9 merged seeds.
- Alternative explanation: the split works only because there are zero error reads.
- Stop if: it fires on more than 5% of pure clusters under injected error, or recovers fewer than 2 seeds.
