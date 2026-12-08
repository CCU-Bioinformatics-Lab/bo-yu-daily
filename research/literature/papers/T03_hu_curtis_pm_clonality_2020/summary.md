# T03 — Hu Z, Li Z, Ma Z, Curtis C. Multi-cancer analysis of clonality and the timing of systemic spread in paired primary tumors and metastases. Nat Genet 2020;52:701–708.

讀取層級：〔論文全文〕Europe PMC／NCBI PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **單一 clone 播種（monoclonal seeding）的轉移灶，私有 clonal SSNV 較多、共享 subclonal SSNV 較少。** polyclonal 則相反。〔論文全文〕
- 作者用空間 agent-based 模擬驗證這個模式。它是「瓶頸 → clonal 突變多、subclone 少」的 SNV 層級證據，但比的是原發／轉移配對，不是單一腫瘤的 truncal 比例 vs clone 數。

## 逐字引句
- Results（fulltext.md 第 41 行）：「Polyclonal seeding is expected to result in a higher JSI than monoclonal seeding due to the higher proportion of shared subclonal SSNVs (higher Ws) and the presence of fewer M or P-private clonal SSNVs (lower Lm and Lp) … These patterns were verified by simulation studies using an established agent-based model of spatial tumor progression」。
- 第 43 行：「monoclonal metastases (n=151) exhibited significantly higher Lm and Lp values than polyclonal metastases (n=48) (P = 6.2 × 10−16 and P = 2.1 × 10−9 …) and significantly lower Ws values (P = 2.1 × 10−12…)」。
- 偵測力限制（第 69 行）：「the majority of tumors (>80% for P or M) were sequenced to standard depth (median=88…), which is likely underpowered to identify polyclonal seeding patterns based on shared subclonal (low frequency) mutations … Simulations show that multi-region sequencing (n=4 from each of P and M) increases the accuracy」。

## 能支持
- 機制：族群經過單細胞瓶頸，新共同祖先之前累積的突變都變 clonal，subclonal 共享突變變少。這是 SNV 層級、有模擬支持的機制。
- 偵測力：深度與取樣數會影響能不能看到 subclonal 結構（作者自述）。

## 不能支持
- 單一原發腫瘤內 truncal 比例和 clone 數的相關（沒做）。
- 「瓶頸」在原發灶內是否常見（本篇談的是轉移播種）。
- short read WES。
