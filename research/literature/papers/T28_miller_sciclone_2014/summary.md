# T28 Miller et al. 2014 PLoS Comput Biol：SciClone

**結論：** 一個實例：AML 原發樣本單獨分析時，最高頻群看起來是一個同質的 founding clone；加入復發樣本後，它被拆成三個子族群。這直接示範「高 CCF subclone 被併進 clonal 群」會同時造成 clone 數少與 clonal 群偏大。另有突變數太少時群數驟降的測試。〔論文全文〕

- 資料：AML 原發＋復發（深度 capture 驗證），MM、TCGA exome；short read。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. 第 39 段：「Analysis of the primary tumor sample in isolation (Fig. 3c) suggests a simple organization consisting of a single subclone and a founding clone containing an IDH2 R140L mutation. … However, simultaneous analysis of the relapse genome further dissects the apparently homogeneous highest-frequency cluster harboring IDH2 R140L into three distinct subpopulations of cells」。
2. 第 41 段：隨機抽部分變異重做 clustering；群數在變異數足夠時「fairly constant」，太少時「drops precipitously」。
3. 第 42 段（Fig. 4b）：改變兩群距離，評估「the limits of cluster separability」。

## 能支持什麼

- 機制實例：單一樣本無法分開 CCF 接近 1 的 subclone 與 clonal 群；分開後 clone 數增加、clonal 群變小。
- 突變數少時群數被低估（偵測力）。

## 不能支持什麼

- 只是單一病例與方法示範，不是 cohort 統計。
