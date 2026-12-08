# S04 Adhikari 2025 CSBJ：6 位 AML，同一樣本比 WES（bulk）與 Tapestri scDNA 的 clone 數

**結論：** bulk WES 找到的 clone 比 scDNA 多（每樣本中位數 3.5 vs 2.5）〔論文全文〕。作者歸因於 WES 覆蓋的突變較多，不是 bulk 高估。scDNA 只測 panel 基因，兩者不在同一組突變上比，所以不能拿來判斷 bulk 高估或低估。

## 逐字引句（〔論文全文〕）

- Results 3.3："Comparing the number of clones, WES yielded more clones per sample (median 3.5) than scDNA-seq (median 2.5) shown in Table 2. This was expected, as WES covers a substantially larger spectrum of variants."
- Abstract Results："WES detected more variants and clones due to broader coverage, while scDNA-seq provided clonality results for targeted genes revealing zygosity and rare clones."
- Discussion："Inconsistencies in results from different tools have been an issue for a long time ... We initially selected two widely used methods, PyClone and PhyloWGS."

## 能支持什麼、不能支持什麼

- **能：** clone 數依「用多少突變」而變：同一樣本，突變多的平台分出更多 clone〔論文〕。這是 clone 數為操作定義的又一例（同 T50）。
- **不能：** scDNA 是 targeted panel（drivers），不是全部 SNV 的真值；樣本少（6 位、約 10 個樣本）。沒報 truncal 比例。
- 每樣本 clone 數：Table 2 有（WES 與 scDNA 各一欄）。truncal 比例：沒有。
