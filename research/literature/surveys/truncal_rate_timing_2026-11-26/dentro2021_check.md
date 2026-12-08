# 核對：Dentro 2021 有沒有直接研究「truncal 比例 vs 樹拓樸／clone 數」（2026-11-28）

**結論：沒有直接研究。** 全文沒有拿 clonal（truncal）SNV 比例去和直線／分支、或 subclone 數做相關。最接近的只有三件事：subclonal 比例和突變量不相關、直線／分支比和突變量不相關、melanoma 的 subclone 可能被大量 clonal 突變遮住。我們的「subclone 數越多，clonal 比例越低」是〔再分析〕，不是作者結論。

**讀法：** Europe PMC fullTextXML（PMC8054914）轉純文字，逐段讀 Results「Pervasive ITH」「Complex phylogenies」與 STAR Methods「Power analysis」「Correlation between fraction of subclonal mutations and mutation burden」。關鍵字：fraction of subclonal、number of subclones、linear、branching、clonal fraction。全部是〔論文全文〕。限制：Figure S2–S4、Figure 4 的圖本身沒看，只讀圖說。

## 1. truncal（clonal）比例：作者研究了什麼

- 癌別差很大，而且找不到解釋變數：「Comparing these values with the SNV burden, the fraction of the genome affected by CNAs, the frequency of WGD per cancer type, and our nrpcc power measure showed that none of these metrics explain this wide variation (Figures 3F–3I).」
- 和突變量：癌別層級看起來負相關，個別腫瘤層級沒有：「Although we observed that cancer types with a higher mutation burden showed lower fractions of subclonal SNVs (Figures 3B and 3F), we did not see a similar relationship when evaluating individual tumors」；Methods：BH 校正後只有 glioblastoma、medulloblastoma、colorectal 顯著（Figure S2C）。
- 觀測偏差：「44% of variants are missed, and 26% of subclonal mutations appear to be clonal (Figure S3)」（PCAWG 5 個多區域前列腺腫瘤）。

## 2. 樹拓樸（直線／分支）：作者研究了什麼

- 方法是 read 上的 SNV 對 phasing（cis＝parent-child，trans＝sibling），不是從 CCF 建整棵樹。
- 分支比直線多：「two subclones are 3.11-fold more likely to have sibling than parent-child relationships (bootstrapped 95% confidence interval [1.71; 7.50])」；TRACERx 為 2.86。
- 和突變量無關：「we do not observe a difference in mutation burden between callable samples reporting linear versus branching read pairs (Figure 4F; Wilcoxon rank sum test, p = 0.594)」；TRACERx「Spearman's rho = 0.171, p = 0.117」。
- **沒有**拿 clonal 比例比較直線與分支。

## 3. subclone 數：作者研究了什麼

- 主要受偵測力決定：「nrpcc is a strong factor influencing the number of identified subclones in a sample, whereas the total number of mutations identified does not impact the reconstruction (Figure S2A).」
- 95.1%（1,621／1,705）至少有一個 subclone，是下限。
- subclone 越多，phasing 證據越多：「tumors identified to contain higher numbers of subclones are enriched for linear and branching pairs (p = 3.9 × 10−15; Figure 4C)」。
- 最接近「truncal 多 → subclone 少」的一句（偵測問題，不是生物因果）：melanoma 有 8 例被判為 clonal，但 phasing 顯示有 1–2 個 subclone，「these might be obscured by large numbers of clonal mutations in these tumors.」
- 突變特徵變化大的樣本，subclone 較多（Figure 5E）：「samples with the largest changes tend to be the most heterogeneous」。
- **沒有**拿 clonal 比例和 subclone 數做相關。

## 4. 對我們的意義〔推論〕

- 第 9 節的 PCAWG 表（subclone 0→3，比例 1.00→0.35）是用 Dentro 公開表的〔再分析〕，作者沒做這個比較。相關有一部分是算法造成的：每多一個 subclone 就分走一些 SNV；clonal 突變很多時 subclone 也較難偵測（作者 melanoma 那句）。
- Dentro 能支持的只有：突變「量」和直線／分支無關。不能支持「truncal 比例和樹形無關」，因為比例和突變量是不同的量。
- 要找直接證據，下一步是 TRACERx421（Frankell 2023）的樹與 truncal 比例。
