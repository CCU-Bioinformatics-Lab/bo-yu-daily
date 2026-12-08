# T62 — Matsui Y, Niida A, Uchi R, et al. phyC: Clustering cancer evolutionary trees. PLoS Comput Biol 2017;13:e1005509.

讀取層級：〔論文全文〕Europe PMC 全文 XML；S1 Text 沒看。行號指本目錄 `fulltext.md`。方法論文；真實資料：Gerlinger 2014 ccRCC 8 棵樹、Zhang 2014 肺腺癌 11 棵樹（short read 多區域 WES）。程式公開 https://github.com/ymatts/phyC 。

## 結論
- 樹先「註冊」到二分參考樹，邊長除以病人總 SSNV 數，再分群。作者明說這是因為 subclonal 比例被認為和臨床有關 → **分群輸入已含 trunk 比例**。
- ccRCC 3 群：群 1 trunk 占 60%，群 2（平行演化）20%，群 3 10%。NSCLC 2 群：「trunk accumulation」vs「balanced accumulation」，對應未復發 vs 復發。〔論文全文〕
- n 很小（8、11），描述性。

## 逐字引句
- 第 213 行（Fig 4 圖說）：「Expansions in cluster 1 occurred with x = 0.6; (i.e., the proportion of SSNVs in the trunk is 60%). This result is in contrast to that obtained for cluster 2 (x = 0.2) and cluster 3 (x = 0.1). Trees in cluster 2 show gradual growth of sub-clonal diversity curves」。
- 第 105 行：「we consider that the ratio of the number of accumulated SSNVs is an important factor to characterize and compare the cancer evolutionary trees, and we divided each edge length by the total number of SSNVs within patients.」
- 第 59 行：「These studies indicate that both the branching patterns and fraction of SSNVs in sub-clones are important factors for identifying the cancer type or phenotype of related subgroups.」
- 第 245 行：「the tree shape of cluster 1 and 2 are characterized by trunk accumulation and balanced accumulation-like shape.」

## 能支持
- 樹形分群和 trunk 比例會一起分開（同癌別 ccRCC 內）。
## 不能支持
- 獨立關係（trunk 比例是分群特徵之一）；統計推論（n = 8／11）。
