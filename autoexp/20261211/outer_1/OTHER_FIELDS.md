> 子代理原文（其他領域），主代理 2026-12-11 照原文存檔。

I found two methods to borrow, both from polyploid plant genetics (potato and blueberry are 4n to 6n). Both have the same structure as our problem: read counts on a copy whose integer dosage is unknown.

**1. Treat dosage as a hidden variable with a shared prior: updog (polyploid genotyping)**
- **What it is:** At each SNP, updog marginalises the unknown dosage k ∈ {0..K} out of a beta-binomial likelihood. It learns one prior on k across all loci (options include "norm", "flex", "bb" and "s1"), plus a bias and an overdispersion term.
- **Source:** Gerard et al. 2018, *Genetics* 210:789, "Genotyping Polyploids from Messy Sequencing Data" ([PMC6218231](https://pmc.ncbi.nlm.nih.gov/articles/PMC6218231)). Priors are covered in Gerard & Ferrão 2020, *Bioinformatics*. R package `updog` ([CRAN](https://cran.rstudio.com/web/packages/updog/refman/updog.html)).
- **How it maps:** Each mutation i belongs to cluster j with cell fraction φ_j. The expected alt fraction is ρφ_j·m_i / c_i on its haplotype, plus normal-cell dilution.
  - Replace the "single-copy only" fit with an EM that sums over m ∈ {1..c} inside each mutation's likelihood.
  - Give m a shared "burst" prior: π₁ on m=1, π_c on m=c, and a small ε spread over the middle values. Learn these weights once from all mutations on c≥2 segments, the way updog learns its prior across loci.
  - The shared prior stops each mutation from picking whatever m best fits a wrong φ. Without it, φ and m trade off freely (φ·m/c), which is the failure we see.
  - For mixed copy-number states, extend the sum to cover (state, m) pairs.
- **30-min test:** Simulate 1,000 SNVs in 4 clones with WGD (c=2–4, m drawn as 1 or c with probability 0.5/0.5, plus 5% middle values), purity 0.5, 60x. Compare three versions: (a) current single-copy fit, (b) sum over m with a uniform prior, (c) sum over m with the learned {1, c, ε} prior. Score clone count and the true-tree count.

**2. Use reads that span both mutations to tell which copies they share: WhatsHap polyphase**
- **What it is:** It clusters long reads by which alleles they carry together, then threads the k copies through those clusters with dynamic programming. It stays accurate where copies are near-identical.
- **Source:** Schrinner et al. 2020, *Genome Biology*, "Haplotype threading: accurate polyploid phasing from long reads" ([10.1186/s13059-020-02158-1](https://link.springer.com/10.1186/s13059-020-02158-1), [PMC7504856](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7504856/)).
- **How it maps:** Take mutation pairs A and B on the same haplotype that share spanning reads.
  - If A has m=c, A is on every copy, so every read carrying B also carries A (the conditional fraction is about 1).
  - If both have m=1 but sit on different copies, they never appear on the same read.
  - So the count of B-reads that also carry A is a likelihood term on the pair's dosages. Add it to method 1's EM as a pairwise term, like the copy-cluster scoring in polyphase.
  - This splits early (m=c) from late (m=1) mutations at the same alt fraction, and it also gives a pre/post-WGD ancestry edge for the tree.
- **30-min test:** Use the same simulation, with long reads that span 5–10 kb so a few percent of pairs have spanning reads. Add the pairwise term and measure how often m is assigned correctly with and without it, and whether clone count improves for clusters that share the same φ·m/c.

**Caveat:** Within cancer genomics, MutationTimeR (Gerstung et al.) already does the "sum over m" step. What updog adds is the learned shared prior on m, and what polyphase adds is using reads to separate copies.
