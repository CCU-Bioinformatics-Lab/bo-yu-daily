# 子代理原文（外圈 1 其他領域 subagent，2026-12-11）

I found two methods worth borrowing. Both can run as an external clustering step, and both target the whole-genome-doubling (WGD) failure. Citations are from memory; I did not search the web, so check the DOIs before citing.

**1. Treat copies per mutation as one value per group (polyploid genotyping: updog / fitPoly)**
- **What they do:** updog fits read counts from polyploid plants, where each marker has an unknown integer dosage from 0 to K. It models allele bias and overdispersion with a beta-binomial. The key move: it never guesses dosage marker by marker. It marginalises over dosage under a shared prior on how dosages are distributed. In a cross between known parents, that prior is fixed by the parents' genotypes, so dosage behaves like a property of the group, not of each marker. fitPoly does the same with a mixture model whose class proportions are tied together.
  - Gerard, Ferrão, Garcia & Stephens 2018, *Genetics* 210:789–807, https://doi.org/10.1534/genetics.118.301468
  - Voorrips, Gort & Vosman 2011, *BMC Bioinformatics* 12:172, https://doi.org/10.1186/1471-2105-12-172
  - Forensic mixture analysis uses the same idea, enumerating each contributor's genotype together with the mixture proportions (EuroForMix: Bleka, Storvik & Gill 2016, *FSI Genetics* 21:35–44).
- **How it applies here:** make the latent state a pair (clone k, copies m) instead of m per mutation.
  - On haplotype h: alt_h ~ BetaBin(n_h, π·CCF_k·m / (π·c_h^k + (1−π)·1)), with m ≤ c_h^k. Here π is purity and c_h^k is the integer copy number of haplotype h in clone k.
  - Under WGD, m is tied to the clone's position in the tree. A mutation that happened before the doubling sits on both copies of its haplotype (m = 2 for a 1→2 doubling). A mutation after it sits on one copy (m = 1).
  - So m becomes one value per cluster: "pre-WGD" or "post-WGD", like the parental type in a cross. Mutation-by-mutation, m = 2 at CCF 0.5 and m = 1 at CCF 1 look identical. At cluster level they are no longer exchangeable: one choice forces a specific WGD timing on every mutation in the group, and only one timing fits all of them.
  - Use the per-haplotype counts and integer copy numbers directly. Keep updog's overdispersion and bias terms.
  - For partial labelling: unlabelled mutations use the summed-haplotype likelihood, which marginalises over h. That way they never pretend to carry label information.

**2. Read co-occurrence graph plus copy-level phasing (viral quasispecies: CliqueSNV; polyploid phasing: WhatsHap polyphase)**
- **What they do:** CliqueSNV tests each variant pair for linkage from its 2×2 read-pattern table, builds a graph of significantly linked pairs, and reads haplotypes off as cliques. Polyphase ("haplotype threading") groups long reads into k copies using pairwise read similarity plus dosage, at ploidy above 2.
  - Knyazev et al. 2021, *Nucleic Acids Research* 49(17):e102, https://doi.org/10.1093/nar/gkab576
  - Schrinner et al. 2020, *Genome Biology* 21:252, https://doi.org/10.1186/s13059-020-02158-1
- **How it applies here:** for each same-haplotype pair with enough spanning reads, use a multinomial likelihood on N11/N10/N01/N00 to classify the pair as one of:
  - same copy and same clone: only 11 and 00 patterns
  - X ancestral to Y: 11 and 10, with N01 ≈ 0
  - Y ancestral to X: 11 and 01, with N10 ≈ 0
  - mutually exclusive (sibling branches, or different copies after WGD): N11 ≈ 0
- **The WGD-specific payoff:** copy number can be counted from reads. Suppose X co-occurs with Y and with Z, but Y and Z never share a read. Then X sits on at least 2 copies, so it is pre-WGD (m = 2). Such pairs pin m for the mutation directly, with no need to infer it from the allele fraction. Pairs with no spanning reads give no evidence.
- **How to use it:** turn the pair classes into soft must-link / cannot-link terms and ancestry edges in the clusterer from method 1.
  - Fix m wherever it can be counted, and let those mutations anchor their cluster's pre/post-WGD label.
  - Ancestry edges constrain the tree directly, like the four-gamete test in population genetics.
  - Caveat: two post-WGD mutations from the same clone on different copies show "exclusive", which looks like siblings. Only score exclusive pairs once copy assignment is known, as polyphase does.

**Not recommended:** DESMAN (Quince et al. 2017, *Genome Biology*) and StrainFinder (Smillie et al. 2018, *Cell Host & Microbe*) also handle mixtures, but they depend on several samples, so they fit your single-sample case poorly.

**Order to try:** method 1 first, as a joint EM over (clone, pre/post-WGD) labels. Then add method 2's pair likelihood as a prior. This also connects to finding (b): co-occurrence evidence grows with read length rather than depth, so it adds information that more depth of plain counts does not supply.
