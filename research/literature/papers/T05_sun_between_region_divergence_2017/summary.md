# T05 — Sun R, Hu Z, Sottoriva A, et al. Between-region genetic divergence reflects the mode and tempo of tumor evolution. Nat Genet 2017;49:1015–1024.

讀取層級：〔論文全文〕Europe PMC／NCBI PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **選擇強但沒有完成 sweep 時，區域間分歧大；接近中性時，可偵測的 ITH 多在早期產生。** 這是空間模擬加真實多區域資料的機制研究。〔論文全文〕
- 作者也說：多取區域比加深單一樣本更能分辨演化模式。
- 沒有量 truncal 比例 vs clone 數。

## 逐字引句
- Results（fulltext.md 第 54 行）：「All of the statistics increased in value under stronger selection (s≥0.02) relative to the neutral/neutral-CSC/weak selection (s=0.01) models. This suggests that selection causes characteristic and detectable genetic divergence between regions when it fails to result in complete sweeps」。
- 第 44 行：「under stronger selection (s≥0.02), multiple subclone expansions occur in different regions of the virtual tumor」。
- Discussion（第 96 行）：「while at least two regions are required to robustly distinguish public versus private alterations, inclusion of sequencing data from additional regions yielded greater discrimination between different modes of evolution and was more informative than deeper sequencing of a single sample.」
- 第 70 行：現有 clustering 方法「assume … that a limited number of dominant subclones underwent clonal expansion」。

## 能支持
- 機制：選擇強度決定是否出現多個 subclone 擴張；完成 sweep 才會把 subclonal 變成 clonal。可作為「sweep → 主幹長、subclone 少」的模擬依據〔推論：作者沒報主幹比例〕。
- 取樣：單一樣本對演化模式的辨識力有限。
- 重建：VAF clustering 本身假設少數主要 subclone，clone 數部分是方法假設的產物〔推論〕。

## 不能支持
- 真實腫瘤裡 truncal 比例與 clone 數的實測相關。
- 只有幾例真實腫瘤（COAD、ESCA、LUAD、LUSC、GBM），short read。
