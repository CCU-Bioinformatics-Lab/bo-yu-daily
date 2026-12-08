# T02 — Turajlic S, Xu H, Litchfield K, et al. Tracking Cancer Evolution Reveals Constrained Routes to Metastases: TRACERx Renal. Cell 2018;173:581–594.

讀取層級：〔論文全文〕Europe PMC／NCBI PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **瓶頸（bottleneck）讓 clonal 比例變高。** 轉移灶的 clonal 比例 0.87，配對原發灶 0.32；已校正取樣區域數。〔論文全文〕
- 比例是 **driver panel 事件**（突變＋SCNA），不是全部 SNV。沒有量比例和 clone 數的關係。

## 逐字引句
- Results「Overview of the Cohorts」（fulltext.md 第 103 行）：「Consistent with evolutionary bottlenecking, metastases were significantly more homogeneous (proportion of clonal variants = 0.87) compared to primary tumors (proportion of clonal variants = 0.32, p = 3.6 × 10−13, adjusted for the varying number of profiled regions)」。
- STAR Methods 統計（第 364 行）：「We tested for difference in driver event count/clonal proportion between primary and metastatic samples using linear regression, including biopsy number per sample as an independent term in the regression model.」
- Discussion（第 189 行）：「In primary tumors characterized by low ITH and high wGII, metastatic competence is acquired within the most recent common ancestor, which drives rapid dissemination」。

## 能支持
- 機制：單細胞（或少數細胞）建立新族群 → 共同祖先晚 → clonal 比例高。這和「sweep 讓主幹長」是同一類機制，driver 層級有實測。
- 作者把取樣區域數當共變數，表示他們認為區域數會影響 clonal 比例。

## 不能支持
- 全 SNV 層級的 truncal 比例（panel 只有 driver 基因）。
- clone 數 vs 比例的相關（沒做）。
- 原發灶內 sweep 的直接證據；這是原發 vs 轉移的比較。
