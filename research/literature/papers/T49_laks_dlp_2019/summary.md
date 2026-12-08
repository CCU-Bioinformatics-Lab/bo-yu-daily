# T49 Laks 等 2019：DLP+ 大規模單細胞全基因體定序（Cell）

**結論（單細胞，short read）：** 同一位卵巢癌病人的 3 株細胞株（原發 1、復發 2），用 copy number 分出 9 個 clone，再合併每個 clone 的細胞呼叫 SNV。14,068 個 SNV 中 28% 是祖先（ancestral），9% clone 專屬，63% clade 專屬。〔論文全文〕

## 逐字引句

- （Results）："we used dimensionality reduction and clustering ... to identify 9 cell subsets with shared copy number profiles as a first approximation to clones (subsets with ≥ 50 cells, 891 cells retained)."
- （Results）："A total of 14,068 SNVs passed thresholding of which 84% fit perfectly with the inferred phylogenetic tree, 28% predicted as ancestral, 9% clone specific and the remaining 63% clade specific."
- 叢集風險（STAR Methods）："a poor clustering will introduce a fraction of contaminating cells in each cluster, resulting in SNVs being called as present in all clones"

## 能支持什麼

- 一個「clone 數＋ancestral 比例」同時報告的單細胞真值樹例子：9 個 clone，ancestral 28%（分母是全部 clone 合併的 SNV）。

## 不能支持什麼

- 分母是全部 clone 的 SNV 合併（像 B2905 的 7.89%），不是單一 bulk 的 truncal 比例，也不是每個 clone 的比例。
- 3 個時間點（含復發）的細胞株，不是單一 bulk；只有 1 位病人。clone 由 copy number 定義，數目取決於門檻（≥50 細胞）。
