（子代理原文，外圈 1 跨領域借法；英文原文）

I checked two sources by web search: the CliqueSNV paper and its PubMed entry, and the Binkiewicz et al. paper with its arXiv version. I read no local files.

**Method 1: CliqueSNV (viral quasispecies haplotype reconstruction)** — Nucleic Acids Research 2021 (PMID 34214168).
- Core idea: every pair of variant sites covered by the same reads is tested: linked / forbidden (never co-occurs beyond error) / unclassified. Maximal cliques in the linked graph become candidate haplotypes; EM assigns reads and estimates frequencies; tests allow for sequencing error; haplotypes down to 0.1% frequency on short-read and PacBio data.
- Mapping: within one HP — same clone: always co-occur; nested: descendant reads always carry ancestor, not the reverse; disjoint: never co-occur ("forbidden", ~1–3% read error null). Among same-HP reads carrying A, the fraction also carrying B estimates CCF_B/CCF_A (0.92 vs 1.0); A-only reads well above error → different clones; splits a merged cluster without the VAF gap. Same-event clusters = pre-merged cliques. Labelled pairs as must-link / cannot-link constraints in VAF clustering.
- Cheapest test: on merged 0.89/0.82 runs, count A-only reads on A's HP against a binomial error null (ε = 0.03).

**Method 2: Covariate-assisted spectral clustering** — Binkiewicz, Vogelstein & Rohe, Biometrika 104:361–377, 2017 (arXiv 1411.2158).
- Core idea: regularized graph Laplacian + αXXᵀ (node covariates), spectral clustering on the sum; mis-clustering bounds under a node-contextualized block model; beats either source alone.
- Mapping: nodes = mutations; X = VAF or binomial likelihood profile over a CCF grid; graph = co-occurrence (same-clone evidence), same-event clusters as heavy edges. Caveat: assortative only; keep nested/disjoint as Method 1 constraints.
- Cheapest test: build L_τ + αXXᵀ in ~30 lines on failed runs, sweep α, k-means for K = 3–5, score clone count vs VAF-only.

Order: Method 1 first; Method 2 only if Method 1's pair calls are reliable but too sparse.
Sources: https://pmc.ncbi.nlm.nih.gov/articles/PMC8464054 ; https://pubmed.ncbi.nlm.nih.gov/34214168/ ; https://arxiv.org/pdf/1411.2158 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC5793492
