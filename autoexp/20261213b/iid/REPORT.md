# 子代理原文：5 個不帶 context 的獨立提案（開場，2026-12-13）

提示（5 個相同）：只給目標、資料摘要、硬限制；不讀檔、不用工具；提出一個最可能提高整棵全對率的做法。

## 提案 3
**Proposal: add a per-read methylation term to the tree likelihood. Each clone gets one hidden methylation level, and that level changes along the tree's edges by random drift (Brownian motion). Integrate that level out exactly.**
- Mechanism: every read covering a somatic SNV is alt or same-HP ref; residual = read mean 5mC minus local baseline. Alt reads at a clone-k SNV come from k's subtree; same-HP ref reads from the complement → fraction-weighted mixtures of clone levels μ. Ordering: parent/child vs siblings predict different alt-minus-ref contrasts (siblings' cells enter the ref side). Clustering: an edge carrying a change separates the nested clones.
- Power: ~200 SNVs × ~20 alt reads ≈ 4000 reads per clone, SE ≈ 0.006 vs shift 0.03–0.05; clone level only, not per SNV.
- Implementation: per-SNV alt/ref residual summaries; E = W·μ; μ Gaussian with covariance σ²·(shared path length); closed-form marginal; σ²→0 = current method.
- Simulate: per-read CpG methylation with per-region/HP baseline, heritable per-clone epimutations on edges, read SD ~0.4; sweep shift 0/0.01/0.03/0.05 and number of edges with a shift; opt-in.
- Risk: real differences may sit at specific CpGs or only on some edges; baseline bias ~0.01 could push trees wrong; one tumour does not generalise.

## 提案 5
**Per-read methylation lineage term; per SNV score = alt-read methylation minus same-HP ref-read methylation.**
- Methylation is the only extra signal every read carries; 3+-SNV reads and SV junction reads are too few.
- Ordering: child C's δ shows up in parent B's contrast; a sibling's δ enters with the opposite sign. Clustering: child SNVs include δ_child.
- Power: per SNV SE ~0.13; pooled ~200 SNVs SE ~0.009; the linear-vs-branching difference ≈ shift × fraction factor ≈ 0.01–0.03, borderline, helps large clones most.
- Implementation: MM/ML read means; per-SNV contrast after regressing local CpG density; Gaussian term in MCMC with conjugate Normal prior on δ_k (no thresholds).
- Simulate: per-clone inherited δ, per-locus baseline, read SD ~0.4, CpG count by read length, optional tumour-wide δ; sweep δ {0, 0.02, 0.05}; mixed-K holdouts; δ=0 must not lower accuracy.
- Risk: HG008 shift may be tumour-vs-normal or mapping bias, not lineage → circular. Check first on HG008: do known clones' alt-read shifts differ and nest along the tree? If not, drop.

## 提案 4
**Per-read methylation as a lineage label, so every alt read behaves like a soft read pair.**
- Each read samples its cell's epigenetic state; heritable clone methylation (fluctuating CpGs or HG008-type shift) tells which subtree the read came from.
- Ordering: in a chain A→B, B-alt reads look like A-alt plus B's increment; siblings share none. Same-HP ref read mixtures also discriminate. Uses all alt reads instead of the 0.1–0.2 pairs per read.
- Clustering: ~0.1 SD per-read effect pooled over hundreds of SNVs → SE ~0.01.
- Implementation: per alt read P(m_r|c) = Σ_k∈subtree(c) (w_k/W_c) P(m_r|θ_k); same for ref reads with the complement; Gibbs-update θ_k; start with 1-D read mean β minus normal locus mean.
- Simulate: per-branch shift + inherited fluctuating-CpG flips; per-read CpG calls from the source cell; sweep effect 0 → above HG008; opt-in.
- Risk: signal weak or not clonal; circularity; test on HG008 (8 clones, 119 cell VCFs) for nested vs sibling patterns; fall back to SV junction reads as hard anchors.

## 提案 1
**Per-read methylation as a second, clone-inherited label on every read that covers an SNV ("methylation-mixture" term).**
- Why not (a)/(c): 3+-SNV reads ≈ 0 per clone pair; SV/CN junctions few, almost none under 1+1. Every read covering an SNV carries methylation.
- Mechanism: clone offset δ_k accumulated along edges; alt read of a clone-k SNV → CCF-weighted mean δ over subtree(k); same-HP ref read → outside subtree. Ordering: under branching, ref reads at A's SNVs include B cells (δ_B); under A→B they do not; alt means differ too. Clustering: differ if δ changed on the edge between nested clones. ~2000 reads/clone → SE ≈ 0.009; 0.04 shift ≈ 4 SE.
- Implementation: per-read residual (call − CpG's per-HP mean); drop CpGs within a few bp of the SNV (C>T at CpG); per-SNV alt/ref summaries; Gaussian term; δ Gibbs-updated with Brownian edge prior; O(#SNVs) per move.
- Simulate (opt-in): per-CpG per-HP baseline, per-edge inherited shift 0.03–0.05 (sweep 0–0.08), per-read CpG counts, SD ~0.4, δ=0 null.
- Risk: HG008 shift may be global tumour-vs-normal, local SNV effect or mapping bias → circular. Gate on HG008 with 8 clone labels: if between-clone differences < ~0.02, do not build.

## 提案 2
**Per-read methylation as a second clone-mixture signal with a lineage model in the tree likelihood.**
- Why: 1+1 → no CN/SV breakpoints; 3+-SNV reads rare; pairs only within a read length. Methylation uses every alt and ref read; per-read effect 0.04/0.4 SD, pooled ~200 SNVs × 20 reads SE ~0.007.
- Mechanism: δ_child = δ_parent + jump; alt reads = CCF-weighted subtree mix; same-HP ref reads = cells outside the subtree plus normal (real cells, not leakage). Two observations per clone for one free δ → topology identifiable without linking reads. Clustering weaker (few ref reads from 0.07-CCF cells).
- Implementation: per-SNV sufficient stats (alt, same-HP ref, other-HP baseline); mask CpGs at SNV ±1 bp; linear-Gaussian, integrate δ and baselines in closed form; flag next to pair term.
- Simulate (opt-in): per-locus/HP baseline, SD ~0.4, variable CpGs per read, per-clone offsets along the true tree, effect 0/0.02/0.04/0.08; effect 0 = no-harm check.
- Risk: HG008 shift may be alt-read artefact (CpG gain/loss, mapping, read length, locus epimutation) → circular. Check on HG008 with single-cell clone labels whether alt-read offsets nest as the cell tree predicts.

## 分群（主代理）
- 5／5 同一機制：**每個 clone 一個沿樹繼承的甲基化平移 δ_k；alt read ＝ 子樹混合、同 HP ref read ＝ 子樹外混合；線性高斯、積掉 δ，加進樹似然**。共同的關卡：先在 HG008 用已知 clone 標籤檢查平移是否依 clone 不同、是否照樹巢套；共同的風險：HG008 的平移不是 clone 專屬（循環）。
- 4／5 主動排除 (a) 3+ SNV read 與 (c) SV／斷點（太稀、1+1 幾乎沒有斷點）。
