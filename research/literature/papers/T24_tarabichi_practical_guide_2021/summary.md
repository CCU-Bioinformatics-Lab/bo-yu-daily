# T24 Tarabichi et al. 2021 Nat Methods：subclonal reconstruction 實務指南

**結論：** 指南明寫：單一樣本會低估 subclone 數，而且 subclone 會看起來像 clonal（illusion of clonality）。這是同一個取樣限制造成的兩個結果，所以「clone 少」與「clonal 比例高」可以一起出現。〔論文全文〕

- 性質：方法綜述（含 NRPCC 推導），不是新資料。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. 第 16 段：「Single-sample sequencing, even at high depth, can underestimate the number of subclones, and subclonal populations or mutations can appear clonal (Figure 2). This is called the illusion of clonality」。
2. 第 186 段（Box）：「Single-region bulk sequencing systematically underestimates the number of subclones and locally dominant subclones can be mistaken as clonal」。
3. 第 52 段：兩個 subclone CP 相近時，「clustering algorithms will merge these lineages without further information」。
4. 第 53 段：false negative 會「overestimating the CPs of low frequency subclones because only the higher part of the VAF distribution is observed」。
5. 第 21 段：NRPCC 是關鍵；「In a large single-sample pan-cancer study, most samples with NRPCC>10 exhibited at least one subclone」。第 238 段：Nmut = NRPCC × CCF，Nmut < 3 通常叫不到。
6. 第 47 段：最低 VAF 群可能混了多條 neutral 支系。
7. 第 17 段：單一樣本大 cohort 可看粗略時序趨勢，「as clonality errors due to spatial heterogeneity are likely random」。

## 能支持什麼

- 單一樣本、低 NRPCC 時，「少 clone」與「高 clonal 比例」有共同的技術成因（解析度與空間取樣）。
- 第 17 段說空間取樣誤差「likely random」，這是作者看法；若誤差隨腫瘤特徵（例如 purity）系統變化，就不是隨機。〔推論〕

## 不能支持什麼

- 沒有量化這個聯動，也沒有生物上的因果結論。
