# T25 Caravagna et al. 2020 Nat Genet：MOBSTER，neutral tail 與 subclonal reconstruction

**結論：** 這篇指出反方向的偏差：低深度或低 purity 時，neutral tail 會被當成 subclone，clone 數被**高估**。被誤叫的 tail 突變歸到 subclonal，因此同一個偏差也會壓低 clonal 比例。作者認為多數 PCAWG 樣本（中位 45×）解析度不足。〔論文全文〕

- 真值來源：模擬（branching process，150 個腫瘤，120× WGS，purity 1.0）＋公開高深度資料再分析；short read。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. 第 11 段：「low-depth sequencing and low purity data cause neutral tails to be under-sampled and likely to be mistaken for subclones」；「sequencing depth below 90x/100x and low purity prevents reliable subclonal reconstruction.」
2. 第 19 段：DPclust、pyClone、sciClone 在模擬資料上的 k 誤差；「The detection of spurious extra clusters caused high uncertainty around the clone tree」。
3. 第 27 段：PCAWG「median depth of coverage in this dataset was 45x, with median purity of 65%. According to our power analysis, data at this resolution are not suitable for reliable subclonal reconstruction」。
4. 第 31 段：「Standard analyses of these data therefore risk systematically mistaking neutral tails for subclonal clusters, thus inflating the complexity of the inferred subclonal architectures」。
5. 第 28 段：neutral tail 只在高深度、高 purity 樣本測得到。

## 能支持什麼

- 深度／purity 這個共同因子可以同時讓 clone 數變多、subclonal 突變變多（clonal 比例變低）。所以 PCAWG 類 cohort 裡的「clone 數 ↔ clonal 比例」負相關，可能有一部分是 tail 被誤叫造成。〔推論〕
- 和 T21（低 NRPCC 低估 subclone）方向相反：深度效應不是單向的，要看方法有沒有處理 tail。

## 不能支持什麼

- 沒有報告 clonal 比例 vs clone 數。MOBSTER 的結論本身也有爭議（Tarabichi 等人的回應，T24 參考文獻 158、161）。
