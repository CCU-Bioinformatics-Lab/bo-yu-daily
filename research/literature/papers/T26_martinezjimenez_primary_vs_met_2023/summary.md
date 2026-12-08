# T26 Martínez-Jiménez et al. 2023 Nature：泛癌 primary vs metastatic WGS 比較

**結論：** 轉移腫瘤的 clonal 突變比例普遍比原發高，作者用「單一主要 subclone 播種」或「治療造成的演化限制」解釋（bottleneck）。這篇用 clonal 比例本身當「ITH 低」的指標，沒有獨立估 clone 數，所以不能用來檢驗 clonal 比例和 clone 數的關係。〔論文全文〕

- 資料：Hartwig 轉移 4,784 個＋PCAWG 原發 2,835 個重跑 Hartwig pipeline（PURPLE），short read WGS。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. 第 14 段：「Metastatic tumours showed an overall increase in clonality compared with their primary tumour counterparts」；五個癌別顯著，「ranging from 13.6% increased mean clonality in pancreatic carcinoma to 37.2% in thyroid carcinoma」。解釋：「lower intratumour heterogeneity … may be explained by a single major subclone seeding event from the primary cancer and/or by severe evolutionary constraints imposed by anticancer therapies.」
2. 第 62 段（方法）：PURPLE subclonal likelihood ≥ 0.8 算 subclonal；「average proportion of clonal mutations by dividing the number of clonal mutations by the total mutation burden」。
3. 第 29 段：轉移腫瘤 clonal SBS1 的正規化比例較低（Extended Data Fig. 4f）。

## 能支持什麼

- 成因候選「bottleneck（轉移播種、治療）→ clonal 比例高」有大型 cohort 的相關證據。作者的機制是解釋，不是因果驗證。

## 不能支持什麼

- 沒有 clone 數，所以不能說「clone 少」。clonality 是 PURPLE 每個突變的分類，不是 clustering 結果。
- 原發與轉移是不同病人（unpaired），深度也不同（PCAWG 中位約 45×，Hartwig 約 106×，見 T27），偵測力不同。
