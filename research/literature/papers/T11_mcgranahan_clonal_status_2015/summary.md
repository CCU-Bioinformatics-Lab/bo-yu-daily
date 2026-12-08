# T11 — McGranahan N, Favero F, de Bruin EC, et al. Clonal status of actionable driver events and the timing of mutational processes in cancer evolution. Sci Transl Med 2015;7:283ra54.

讀取層級：〔論文全文〕Europe PMC／NCBI PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **單一樣本的 clonal／subclonal 判定受深度、純度限制，也會有 illusion of clonality。** 作者明說他們可能少算低頻 subclonal 突變、低估 ITH。〔論文全文〕
- 資料是 TCGA 九個癌別的單一樣本 WES；沒有量比例 vs clone 數。

## 逐字引句
- Results（fulltext.md 第 43 行）：「Mutations were classified as clonal … if the upper band of the 95% cancer cell fraction confidence interval was ≥ 1, and subclonal otherwise. We adopted this stringent classification to ensure that the number of subclonal mutations was not overestimated.」
- 第 47 行：「At a sequencing depth of 70, the probability of detecting mutations at a variant allele frequency (VAF) of 0.1 is estimated to be 0.98; however, the probability is reduced to 0.69 when attempting to detect a variant with a VAF of 0.05. Thus, in our analysis, we may have underestimated the number of low-frequency subclonal mutations.」
- Discussion（第 125 行）：「mutations from single biopsies may give the illusion of clonality, that is, although a mutation appears to be present in every cell from one tumor biopsy, it can be entirely absent from other regions of the same tumor」。

## 能支持
- 偵測力：深度低 → 少算 subclonal → truncal 比例偏高、subclone 偏少。這是「兩者負相關」的一個非生物來源〔推論〕。
- clonal 門檻（CCF CI 上界 ≥ 1）是方法選擇，會改變比例。

## 不能支持
- 比例 vs clone 數的實測關係。
- 單一樣本 short read WES，不是多區域（放在線 1 是因為它是 TRACERx 團隊的方法基礎）。
