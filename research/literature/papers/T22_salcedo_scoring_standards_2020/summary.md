# T22 Salcedo et al. 2020 Nat Biotechnol：subclonal reconstruction 評分標準

**結論：** 這篇設計了 Clonal Fraction（CF）指標。理由是專家認為「把 clonal 群和 subclonal 群合併」比「合併兩個 subclonal 群」更嚴重，而既有指標抓不到。這表示「subclone 被併進 clonal」是領域公認的一種錯誤型態；但這篇沒有量它多常發生。〔論文全文〕

- 真值來源：模擬（BAMSurgeon＋相位化的 GIAB BAM，short read）；生成程式公開。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. 第 25 段：「we added one metric, the Clonal Fraction (CF), which scores the accuracy of the predicted fraction of mutations assigned to the clonal peak. … experts tended to favour the merging of two subclonal clusters over merging of the clonal cluster with a subclonal cluster, which was not captured by other metrics. The fraction of (sub)clonal mutations is indeed a biologically relevant measure that varies widely across cancer types」。
2. 第 59 段：mutation assignment（SC2A）表現差，和有效深度強相關，「each additional doubling in read-depth increasing reconstruction score by about 0.1」；60× 以上趨於平穩。

## 能支持什麼

- 「clonal 與 subclonal 合併」被當成獨立的錯誤型態，需要專門指標。

## 不能支持什麼

- 沒有報告方法實際上偏向合併 clonal 與 subclonal 的頻率或方向。
