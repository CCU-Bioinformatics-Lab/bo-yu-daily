# 子代理原文摘錄（外圈 1：方向）
Recommendation: adjacent problem first (A), with B as a cheap fix alongside. C optional.
A. Adjacent problem: score the tree at group level and treat per-SNV assignment as limited by the data (surprises 2, 3). Estimate K, CCFs and parents from a likelihood summing over assignments; report "tree exact" and "assignment vs oracle limit" separately. Expected: tree exact toward ~44–46/50 even at 20 kb/5 per Mb; per-SNV stays ~37. Alt: group separability used true params. Stop: ≤ 3 more trees than current.
B. Change representation: caller-aware likelihood (truncated binomial at k alt reads), simulator opt-in filter (surprise 1). Expected ~4 trees with CCF ≤ 0.15. Stop: < 2 recovered.
C. Second per-SNV label independent of CCF: trinucleotide context / signature per clone (surprise 3). Not a long-read feature; price of a second label. Stop: oracle assignment < 42/50 at cosine ~0.8.
