# T07 — Yates LR, Gerstung M, Knappskog S, et al. Subclonal diversification of primary breast cancer revealed by multiregion sequencing. Nat Med 2015;21:751–759.

讀取層級：〔論文全文〕Europe PMC／NCBI PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **triple negative 乳癌中，腫瘤越大，ITH 越高；作者明說因果方向不清楚。** 兩種解釋：異質性高的腫瘤長得大，或腫瘤大到一定程度後完整 sweep 變得不可能。〔論文全文〕
- 多灶腫瘤的各灶內有完整 clonal sweep。
- 重建有 cluster 大小門檻（≥150 個替換或 ≥2%），影響可分出的 clone 數。

## 逐字引句
- Results（fulltext.md 第 77 行）：「We detected a trend towards a greater degree of heterogeneity with increasing age at diagnosis (p = 0.05, F-test) and larger tumor size (p = 0.005, F-test) amongst triple negative cancers.」
- Discussion（第 114 行）：「we find a correlation between tumor size and degree of heterogeneity in triple negative breast cancer. The direction of causality is unclear – it may be that tumors with profound heterogeneity grow to larger sizes, or it may be that beyond a certain size, complete clonal sweeps, where an especially fit clone expands to replace all other subclones in the tumor, become unlikely.」
- 第 64 行：「during the growth of each focus, complete ‘clonal sweeps’ had occurred in which a clone completely replaced all other tumor cells in that focus.」
- Methods（第 264 行）：「We attempted to reconstruct phylogenetic trees … using all clusters that are estimated to contain at least 150 substitutions or >=2% of all clustered substitutions.」
- 第 105 行：「The proportion of structural variants that are subclonal broadly matched the proportion of subclonal substitutions (r = 0.94)」。

## 能支持
- 「sweep 頻率 ↔ 異質性」是作者提出的機制假說之一，且作者明說不能定因果。
- 重建解析度：clone 數受 cluster 最小大小門檻影響（方法定義）。

## 不能支持
- heterogeneity index 是樣本間突變頻率不一致度，不是 truncal 比例，也不是 clone 數。
- 腫瘤大小相關只在 triple negative 子群、趨勢性 p 值。
- 大部分樣本是 targeted panel；WGS 只有 10 例。
