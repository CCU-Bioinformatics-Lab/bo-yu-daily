# T61 — Liao G, Liang X, Ping Y, et al. Revealing the subtyping of non-small cell lung cancer based on genomic evolutionary patterns by multi-region sequencing. Cancer Med 2020;9:9485–9496.

讀取層級：〔論文全文〕Europe PMC 全文 XML；公式是圖檔沒取到（只有變數說明）；Table S1–S3 沒下載。行號指本目錄 `fulltext.md`。資料：TRACERx100（Jamal-Hanjani 2017）再分析，short read 多區域 WES，只用 non-synonymous 突變、Dollo parsimony 建樹。

## 結論
- **同一癌別（NSCLC）內，依樹形分 3 個演化亞型，ITH 指標不同：** 亞型 1（分支長≈trunk、分支演化，19 人）branched diversity 中位數 5.85、亞型 3（trunk 短、不對稱，24 人）3.31、亞型 2（長 trunk 短分支，57 人）0.30；ITH index（subclonal／clonal，PyClone）亞型 1 最高（p = 0.017、0.048）。〔論文全文〕
- **循環：** 亞型是用「標準化後的邊長向量」（trunk 長度÷總突變數是第一個元素）做階層分群得到的，所以 trunk 比例本來就是分群的輸入；「亞型間 trunk 比例不同」有一部分是定義造成的〔推論〕。
- 亞型 1 腫瘤較大（p = 6.27e-3、2.26e-3），校正樣本數後仍在 → 腫瘤大小是混淆。

## 逐字引句
- 第 105 行：「We found the patients in both subtype 1 (median = 5.85) and subtype 3 (median = 3.31), showed significantly higher branched diversity than subtype 2 (median = 0.30) (p = 3.34e‐09 and 9.93e‐11, respectively) (Figure 3C). … Similarly, the patients within subtype 1 exhibited the highest ITH index (see Materials and Methods) compared with the other two subtypes (p = 0.017 and 0.048, respectively) (Figure 3D).」
- 第 107 行：「The first subtype consisted of patients with branches of the phylogenetic trees which were similar to the length of trunks and exhibited branched evolutionary pattern. … In contrast, the trees of the second subtype patients presented long trunks and short branches (Figure 3F).」
- 第 109 行：亞型 3「the length of the trunk was shorter compared to the branches. Further, the evolutionary branch length of most phylogenetic trees was asymmetrical」。
- 第 41 行（Methods）：「Then we standardize the length of the edges. The normalized length of the trunk of 0.214 (3/14, the sum of all edge lengths is 14)」。
- 第 119 行：亞型 1「had significantly larger tumor size compared to the other two evolutionary subtypes」。

## 能支持
- 同癌別內，不同樹形類別的 trunk／ITH 指標分布不同（描述＋檢定）。
## 不能支持
- 「樹形和 truncal 比例獨立相關」：分群輸入已含 trunk 比例。
- 同 truncal 比例下樹形是否多樣：沒報。
