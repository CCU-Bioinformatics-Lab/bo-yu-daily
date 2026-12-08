# T20 Raynaud et al. 2018 PLoS Genet：泛癌 ~6,000 個 TCGA 腫瘤的 clone 數與 clonal／subclonal 突變數

**結論：** 這篇沒有直接比「clonal 比例 vs clone 數」。它報告 clone 數和定序深度、突變數、CNA 數正相關，並分開列 clonal 與 subclonal 突變「數」。它的 S1 Table 有每個樣本的 clone 數、clonal 數、subclonal 數，可以再分析。〔論文全文〕

- 資料：TCGA exome，單一樣本，PhyloWGS（加 EXPANDS 對照）。不是 long read，只當背景。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. **clone 數受深度影響（偵測力）。** 第 18 段：「estimated number of clones per tumor were positively correlated with the mean number of reads covering a mutated site (mean RMS) (corS = 0.39, Fig 1C) confirming that deep sequencing is beneficial to detect rare variants and clones.」AML 內 corS = 0.75（第 19 段）。
2. **clone 數和突變數、CNA 數正相關。** 第 20 段：「the inferred number of clones correlated with the total number of mutations per sample (corS = 0.39, Fig 1D)」；CNA 數 corS = 0.26。
3. **clonal 比例範圍。** 第 38 段：「Tumor types in our human dataset exhibited a variable average number of clonal mutations, with most of them ranging between 30 to 60% of their total number of mutations」。皮膚黑色素瘤 clonal 最多，作者解釋為轉移樣本：「the root of the tumor phylogeny is likely to represent the clone that was able to migrate from an advanced primary tumor and seed the metastasis.」
4. **ITH 最高的腫瘤，clonal 與 subclonal 數都高。** 第 49 段：「tumors with greatest intra-tumor heterogeneity exhibited high numbers of both clonal and subclonal mutations」。注意：這是「數」，不是「比例」。
5. **單樣本 clonal 可能只是局部 clonal。** 第 48 段：「mutations that appeared as clonal, might actually be only "locally clonal"」。
6. **方法偏差。** 第 58 段：深度與突變數不足時，PhyloWGS「the number of clones is likely to be overestimated」；作者說多數 TCGA 樣本在準確區。S3 Fig（第 86 段）：EXPANDS 有「reported bias … for predicting high number of clones in tumors with high number of mutations」。

## 能支持什麼

- clone 數估計受深度與突變數影響，這兩者也會影響 clonal／subclonal 的切分。所以跨樣本的「clone 數 ↔ clonal 比例」相關，可能部分來自共同的技術因子。〔推論〕
- 有公開的每樣本表（S1 Table，`pgen.1007669.s008.xlsx`），可以算 clonal 比例 vs clone 數。

## 不能支持什麼

- 作者沒有算 clonal 比例和 clone 數的相關，也沒有談因果。
- PhyloWGS 的 clone 數是 top 樹的加權平均；clonal 是 root 節點的突變。兩者來自同一個模型，不是獨立量測。
