# T81 — Qi Y, Pradhan D, El-Kebir M. Implications of non-uniqueness in phylogenetic deconvolution of bulk DNA samples of tumors. Algorithms Mol Biol 2019;14:19.

讀取層級：〔論文全文〕Europe PMC 全文 XML 轉純文字（含 LaTeX 殘碼）；Supplementary 沒看。行號指本目錄 `fulltext.md`。

## 結論
- bulk 頻率矩陣常對應多棵同樣合理的樹。樣本越少、突變群越多，解越多。〔論文〕
- TRACERx 100 位病人中位每人 3 個解；減少樣本數後解變多。〔論文〕
- long read 同 read 共現與單細胞可以縮小解空間。〔論文，模擬〕
- 〔推論〕單一樣本時，把 clone 依 CCF 排成一條鏈永遠滿足 sum rule，所以直線樹永遠是可行解；分支樹是否被選，取決於方法的 prior／likelihood。clonal 群（根）則由 clustering 決定。兩者來自重建的不同步驟。

## 逐字引句
- 第 134 行（Fig. 3 圖說）：「This dataset exhibits extensive non-uniqueness of solutions (median of 3 solutions per patient). The number of solutions increased when downsampling the number m of bulk samples」
- 第 156 行：「the number of solutions increases with increasing number n of mutations but decreases with increasing number m of samples.」
- 第 141 行：「If two mutations are observed together on a long read, then one mutation is ancestral to the other.」

## 能支持
- 單一樣本重建的樹形（直線 vs 分支）不可唯一判定 → 樹形類別本身有方法不確定性。

## 不能支持
- clonal 比例的偏差大小（本文不談 clonal 比例）。
