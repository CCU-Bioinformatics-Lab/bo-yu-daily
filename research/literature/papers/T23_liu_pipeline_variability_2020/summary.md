# T23 Liu et al. 2020 Nat Commun：突變偵測工具對 subclonal reconstruction 的影響

**結論：** 這篇直接顯示「pipeline 偏差會同時移動 clone 數與 clonal／subclonal 切分」。SomaticSniper＋Battenberg 偏向預測單一族群（monoclonal），MuTect 偏向多族群，而且多出約一個數量級的 subclonal SNV、clonal SNV 數差不多。單一區域重建平均只找到多區域的一半以下 subclone；單一區域的 clonal SNV 約三分之一在多區域是 subclonal。〔論文全文〕

- 資料：293 個局部前列腺癌 WGS（單一區域，short read），16 條 pipeline；另 10 個多區域腫瘤。真值不是模擬，是 pipeline 間與單／多區域比較。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. **pipeline 一致偏向。** 第 1 段（摘要）：「Pipelines show consistent types of biases, with those incorporating SomaticSniper and Battenberg preferentially predicting homogenous cancer cell populations and those using MuTect tending to predict multiple populations of cancer cells.」
2. **MuTect 多出的是 subclonal SNV。** 第 34 段：「its use was associated with the identification of an order of magnitude more subclonal SNVs, but similar numbers of clonal SNVs as with use of SomaticSniper.」
3. **clone 數變異大。** 第 22 段：中位數 7/16 條 pipeline 同意 subclone 數；任兩條 pipeline 差「1.1 ± 1.3」。
4. **單一區域低估。** 第 48 段：PhyloWGS 多區域「4.6 ± 2.4」vs 單一區域「2.0 ± 0.9」subclone；「the typical single-sample reconstruction identifies fewer than half of the subclones present in the tumour」。
5. **單一區域的 clonal 不全是 clonal。** 第 57 段：「the majority of single-region clonal SNVs were truly clonal in multi-region reconstruction (66.6 ± 29.8%, mean ± SD)」。
6. **定義上的耦合。** 第 95 段：只預測一個族群的解稱為 monoclonal，「the only subclone detected is then termed the clonal node」。也就是 monoclonal 時 clonal 比例按定義為 100%。

## 能支持什麼

- 「clone 少 ↔ clonal 比例高」可以由 pipeline 選擇單獨造成：偏向單族群的 pipeline 同時給出少 clone 與高 clonal 比例；MuTect 類 pipeline 同時給出多 clone 與多 subclonal SNV。這是作者資料的直接結果；「這會在 cohort 內造成負相關」是〔推論〕。
- 單一樣本 clonal 比例是高估方向（約 1/3 單區域 clonal SNV 在多區域是 subclonal）。

## 不能支持什麼

- 作者沒有算 clonal 比例 vs clone 數的相關係數。
- 只有前列腺癌、short read；多區域只有 10 個腫瘤。
