# T09 — Mitchell TJ, Turajlic S, Rowan A, et al. Timing the Landmark Events in the Evolution of Clear Cell Renal Cell Cancer: TRACERx Renal. Cell 2018;173:611–623.

讀取層級：〔論文全文〕Europe PMC／NCBI PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **truncal 突變數＝MRCA 出現前累積的時間。** 突變速率固定時，truncal 比例反映 MRCA（最後一次完整 sweep）有多晚。〔論文全文〕
- 作者明說：用「clonal vs subclonal」直接算會把 MRCA 時間放錯；要用樹。兩個 subclone 時，trunk 只占 1/3 的突變，但 MRCA 其實在 50% 時間。
- MRCA 年齡在病人間差很多；可由一次大事件（chromothripsis）觸發最後一次 sweep。

## 逐字引句
- STAR Methods（fulltext.md 第 391 行）：「imagine a tumor with two major subclones that diverged at 50% of molecular time, with the two subclonal lineages accumulating mutations equally … Then, two thirds of the mutations will be subclonal (one third for each lineage) and one third will arise on the trunk of the phylogenetic tree. Knowing the correct phylogenetic structure allows the MRCA to be accurately placed at 50% molecular time, whereas a naive analysis of clonal versus subclonal mutations may place it at 33% time.」
- Results（第 208 行）：「its arrival demarcates the clonal mutations, found in all tumor cells, from the subclonal mutations … we estimate a wide range of ages at which the most recent common ancestor emerged, from early adulthood through to late middle age」。
- 第 210 行：「the t(3;5) event was what triggered the last complete selective sweep in the tumor—the most recent common ancestor was likely the cell that underwent the chromothripsis catastrophe.」

## 能支持
- **算術機制：** 在同一個 MRCA 時間下，subclone 分支越多，subclonal 突變越多，truncal 比例就越低（作者的例子是 2 個分支）。這說明「clone 數多 → 比例低」有一部分是計算方式本身〔推論，作者只舉 2 分支例子〕。
- truncal 比例同時編碼 MRCA 時間和樹形；不能單獨當 sweep 強度的指標。

## 不能支持
- 實測的比例 vs clone 數相關（沒做）。
- 其他癌別；ccRCC 33 人 WGS，short read。
