# 開場 5 個獨立 subagent 的提案（子代理原文，2026-12-14 13:40）

提示（5 個相同、不帶 context、不讀檔不上網）：單一 bulk long read 樣本重建 clone 樹；資料摘要（HP 分開的 alt/ref、同讀數配對四格、ONT 型 ALT→REF 2.6%、PacBio 0.4%、HP 錯標）；現有做法 SC7 與數字（PacBio 22→32、ONT 22→26、群數對 35→65、上界約 64／120）；請提一個最能改善 ONT 型全對的做法。

分群（主代理）：讀數層 clone 混合似然 = 1、2、3（3／5）；樹形與指派聯合 EM／抽樣（配對似然含錯誤）= 4、5（2／5）。

## 提案 1
**Proposal: score each read as a sampled cell, using a read-level likelihood over whole trees with explicit errors.**

(1) **Mechanism.** A long read covering k SNVs on one haplotype comes from one cell, so it is like a tiny single-cell genotype. For a candidate tree T, with clone fractions φ and per-clone genotype vectors G_c, the score is P(read | T) = Σ_c φ_c · Π_j P(obs_j | G_c,j, ε, τ). Here ε is the ALT→REF miscall rate measured from germline SNPs and τ is the HP mis-tag rate. Candidate trees (including K−1, K and K+1 clones) are ranked by the sum of these scores over all reads, plus the per-SNV VAF term. The number of clones is chosen by held-out read likelihood (cross-validation over reads), not by BIC or fixed cutoffs.

(2) **Data used.** Reads covering two or more SNVs: full genotype vectors, not reduced to pair counts. This includes (ref,ref,…) reads, triples and longer. It also uses the per-SNV alt/ref counts per haplotype and the germline-measured ε and τ. All of this comes from observed reads only.

(3) **Why it should beat the current method.**
- At 2.6% ALT→REF errors, false (alt,ref) observations look like evidence for sibling clones. Pairwise rules or summaries cannot tell them apart from real sibling evidence. With a likelihood, each read can be explained either by an error (weight ε) or by a cell from another branch (weight φ). Evidence then adds up softly instead of flipping a nested-or-sibling decision.
- Reads with 3 or more SNVs give constraints that pairs cannot. One (alt,alt,ref) read can rule out several tree shapes at once. Pair tables throw this away.
- (ref,ref) reads and φ-weighted mixing tie tree shape to clone fractions, which helps under ONT errors where the clone count is the main failure.

(4) **Cheapest experiment.** No new clustering is needed. On the 120 ONT-like holdouts, take the current method's enumerated candidate trees for K−1, K and K+1 and rescore them with the read-level likelihood. Report the exact-tree count (now 26/120) and how often the true tree, added to the candidate set, ranks first. That second number is an oracle check: it shows how close this score gets to the ~64/120 bound. CPU cost is small, because k per read is small and there are few candidate trees.

(5) **Main risk.**
- The gain may be limited if pairs already carry most of the information that can be identified.
- Real errors are not independent (homopolymer or strand-correlated miscalls, HP mis-tags at phase-block edges). That breaks the "one read = one cell, independent errors" assumption, so the model may become overconfident and over-split clones.
- If SNV assignment is wrong upstream, the true tree is not in the candidate set. Fix: an EM step that reassigns SNVs under the read likelihood.

## 提案 2
**My proposal: score whole trees with a read-level likelihood, then refine SNV assignments by EM under that same likelihood.**

**(1) Mechanism.** Treat every read, on its haplotype, as a sample from one unknown clone c. For a candidate tree T with clone fractions f, that read's probability is P(read) = Σ_c f_c · Π_{SNVs on read} P(obs | is the SNV in c or an ancestor of c, ε). ε is the germline-measured ALT→REF rate, and REF→ALT is near 0. A small mixture term covers HP mis-tagging. The log-likelihood summed over all reads replaces the pair-direction votes and thresholds when choosing among trees, clone counts and assignments. EM over reads' clone of origin then reassigns SNVs jointly; a single SNV can no longer be placed on its own.

**(2) Data.** The existing per-read tables, kept as whole read patterns:
- Single-SNV reads (these fix the VAF levels).
- Pairs.
- Every read with 3 or more SNVs, used as a full pattern instead of being split into pairs.
- ε measured from germline het SNPs, and a small HP-mis-tag rate.

No new data is needed.

**(3) Why it should beat the current method.**
- **The ONT error pattern is predictable.** Errors only turn ALT into REF, so a nested pair A⊃B produces (ref at A, alt at B) only at rate about ε·VAF_B. A sibling pair produces it at about VAF_B. That is a sharp likelihood ratio once read counts are weighed against ε. A rule of the form "both directions seen means siblings" treats a 2.6% error pattern as real evidence, which is likely why ONT trees barely moved (22→26) while clone count improved a lot (35→65).
- **Reads with 3+ SNVs check several branchings at once**, which pairs lose.
- **Assignment and tree are scored by one objective.** The gap between 26 and the bound of about 64 is mostly wrong ordering and placement given a roughly right K, and that is exactly what this targets.

**(4) Cheapest experiment.** Keep the current pipeline. For each of the 120 ONT-like holdouts, take its top 20–50 candidates (K, assignment, tree), rescore them only with the read-level likelihood, and pick the best. Compare exact-tree counts against 26/120. Also check how often the true tree is in the candidate list at all, which separates search failures from scoring failures. Only if this gains should you add the EM reassignment step and run it on the PacBio-like set too. Runtime on CPU is small: linear in reads times K, and the candidate list is short.

**(5) Main risk.**
- **Error-model mismatch.** Read-end errors, HP mis-tags that depend on context, and real false-positive SNVs break the simple ε model. They could make the likelihood confidently wrong, for example adding spurious branches.
- **Mitigation:** use reads with an end-trim, add a per-SNV "junk" mixture component, and fix ε from germline data without tuning it.
- **Secondary risk:** if the true tree is rarely in the candidate list, rescoring cannot help. In that case the candidate search is the bottleneck, not the scoring.

## 提案 3
Proposal: a read-level joint likelihood with tree–assignment EM. Score candidate trees and reassign SNVs using a per-read mixture model over clones, instead of per-pair counts and thresholds.

(1) Mechanism: Each long read comes from a single cell. Model each read as drawn from one clone on its haplotype, with weights equal to that clone's cell fraction under the candidate tree. Its alleles at every covered SNV are the clone's genotype (alt if the SNV's cluster is that clone or one of its ancestors) passed through an asymmetric error model: ALT→REF at the germline-measured ε plus an HP mis-tag rate. Summing out the hidden clone of origin gives an exact likelihood for reads covering 1, 2, 3 or more SNVs. Then alternate two steps: (a) pick the best tree among the top-k candidates; (b) hard-reassign each SNV to the clone that maximises its single-read and multi-SNV-read likelihood given that tree. Iterate a few rounds.

(2) Data: the per-read allele vectors on each haplotype (from the BAM, or from read-level pair and triple tables), the HP1/HP2 alt/ref counts per SNV, and the germline-het ALT→REF rate and HP-switch rate.

(3) Why it should beat the current method: under ONT errors a nested pair (A ancestor of B) still produces (ref_A, alt_B) reads at about 2.6%. Pairwise decisions then see "both directions" and call siblings, or they need cutoffs, which is threshold iteration. The mixture likelihood predicts exactly that miscall rate under the nested hypothesis, so those reads cost almost nothing. It also pools evidence:
- across every SNV pair between two clusters, not one pair at a time;
- from reads covering 3 or more SNVs, which pair tables throw away.

The gap between exact trees (26/120) and correct clone counts (65/120, near the 64/120 bound) points to ordering and assignment errors given K. That is exactly where this helps.

(4) Cheapest test: on the existing 120 ONT-like holdouts, take the current method's top-k trees (k about 20). Rescore them with the read-level likelihood only, with no reassignment step, and count exact trees. First check how often the truth is in the top-k, which is the ceiling for this test. If that rescoring helps, add the reassignment loop as step two. Cost: one Rust or numpy scoring function. Runtime is O(reads × clones) per tree, which takes minutes on a CPU.

(5) Main risk: if the truth is often missing from the top-k, rescoring cannot recover it and the enumeration has to be widened. A second risk is that ε measured on germline SNPs may not match somatic sites (context or strand effects). A mis-set ε would systematically bias calls toward nested or toward sibling. Mitigation: fit ε jointly as one free parameter, seeded from the germline value.

## 提案 4
**Proposal: refine the current output with a joint Gibbs/MCMC sampler over SNV-to-clone assignments and tree topology. Score each candidate with one composite likelihood: the per-SNV haplotype alt/ref counts plus the four-cell pair counts, with read errors built in. Report the topology that holds the most posterior mass.**

(1) Mechanism. Today the method makes three separate decisions: clone count, then per-SNV assignment, then tree enumeration. Under ONT, an assignment mistake made early cannot be undone later. The sampler starts from the current output. It resamples each SNV's clone given its pair partners' clones and the current tree, and it proposes topology moves: re-parent a clone, swap parent and child, split or merge a clone. Each move is scored with an explicit read model. The expected pair-cell counts come from the clone fractions and the tree. A per-read ALT→REF miscall (germline-measured ε of about 2.6%) and an HP mis-tag rate are applied on top.

(2) Data. Per-SNV HP1/HP2 alt/ref counts, the 2×2 same-read pair tables, and ε plus the mis-tag rate measured from germline het SNPs. Nothing else.

(3) Why it should beat the current method.
- At 2.6% miscall, a truly nested pair still yields some (alt,ref) and (ref,alt) reads. That spurious "both directions" signal turns nested clones into apparent siblings. A likelihood that expects about ε × depth such reads separates real sibling evidence from error. This is the ONT failure mode.
- Clone count right went 35→65, but exact trees only 22→26. So the loss now sits mostly in assignment and ordering after K is known. Joint resampling lets a pair's evidence about the tree correct individual SNV assignments, and the reverse.
- Picking the topology by summed posterior mass, rather than the single best tree, is more robust when two trees score about the same.

(4) Cheapest test. On the same 120 ONT-like holdouts, fix K and the starting point to the current output and run about 2,000 Gibbs sweeps on CPU (minutes per case). Compare exact trees against 26/120. Rerun with true ε and true K as a ceiling check against the ~64 bound. If even the true-parameter run stays near 26, the sampler is not the bottleneck; stop.

(5) Main risk. A composite likelihood counts the same read several times when it covers three or more SNVs, so the sampler becomes overconfident and gets stuck in one mode. Mitigation: weight each pair term by 1/(number of SNVs on that read − 1) and use a few tempered chains. A secondary risk: if ε is misspecified because the mis-tag rate is wrong, systematic sibling/nested errors come back. Fit the mis-tag rate jointly rather than fixing it.

## 提案 5
**Proposal: score whole trees with a joint likelihood, then reassign SNVs under the winning tree (tree-constrained EM with cluster-level pooling of pairs).**

(1) **Mechanism.** List every candidate tree for K = 3–6 that passes the sum rule. For each tree, run a short EM:
- The E-step gives each SNV a posterior over the tree's nodes. It uses the SNV's own HP-split alt/ref counts plus its same-read pairs, weighted by the current posteriors of the partner SNVs.
- The M-step refits clone fractions, the ALT→REF error rate ε and the HP mis-tag rate τ.
- Pair counts are pooled per node pair, not tested one SNV pair at a time. For a nested pair A ancestor of B, the expected (ref_A, alt_B) count is ε·n(alt,alt), where n(alt,alt) is the number of reads carrying both alts.

The tree is chosen by the best penalized total log-likelihood (BIC or ICL), so K, the assignments and the shape are decided together, not in sequence.

(2) **Data.** Per-SNV HP1/HP2 alt/ref counts, the 4-cell same-read pair tables, and the germline-het estimate of ε, used only as a prior. No truth, no extra data.

(3) **Why it should beat the current method.** Under ONT, 2.6% ALT→REF errors turn true (alt,alt) reads into fake "sibling" (ref,alt) reads. Per-pair decisions cannot tell that noise from real branching: each pair has only about 1–5 reads. Pooled across ~100–300 SNVs per node pair, the expected error count ε·n(alt,alt) becomes precise, so true branching (counts far above it) separates cleanly from noise. Reassigning SNVs under each tree also fixes the stage where we lose the most: clone count is right in 65/120 but the exact tree in only 26/120. The bound of about 64/120 says that headroom is real.

(4) **Cheapest test.**
- Take the 120 existing ONT-like runs. Keep the current pre-clustering as the starting point and add only the per-tree EM and pooled-pair likelihood re-scoring. This is a few hundred lines in haploclone; each run enumerates at most about 100 trees, which is CPU-cheap.
- Report exact trees and clone-count-right out of 120, against 26 and 65.
- Run two ablations: ε fixed at the germline value versus refit, and pooling switched off.
- The run takes hours, not days.

(5) **Main risk.** Pooling needs node assignments that are already roughly right. If pre-clustering wrongly merges two clones, their pooled pairs mix nested and sibling signal, and EM can lock in the wrong tree (local optimum). A related risk: ε may not be uniform (it can depend on context or read end), so a single ε could leave fake branches. Mitigations: restart EM from split and merge proposals of the starting clusters, and let ε vary by read-position bin.
