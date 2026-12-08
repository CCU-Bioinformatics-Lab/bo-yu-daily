# S06 Zhang、Sashittal 2026 Nat Genet：24 個胰臟腫瘤、137,491 顆 single nucleus 的 targeted snDNA-seq

**結論：** driver SNV 平均 74.4% 是 clonal（在所有 clone 的 MRCA 之前）；異質性主要來自 CNV〔論文全文〕。作者說解析出的 subclone 數和測到的細胞數沒有相關〔論文全文〕。只有 driver panel，不是全部 SNV 的 truncal 比例。

## 逐字引句（〔論文全文〕）

- Results："On average, 2.63 clonal driver SNV events (Methods) were covered by our panel, consistent with the number calculated unbiasedly by bulk whole-exome sequencing (WES). Among all driver SNVs identified, on average, 74.4% were clonal in origin (that is, occurred before the MRCA of all clones identified) in keeping with prior estimates."
- 同段："The number of subclones resolved per case was not correlated with the number of single nuclei analyzed, as demonstrated by two edge cases—PC11 had one of the highest patient-level library sizes (16,139 single nuclei) but only three tumor clones, while PC21 had only 329 single nuclei but four tumor clones."
- Methods（trunk 定義）："we simply define the trunk to be the first edge that has a somatic SNV event when traversing the tree in preorder."
- Abstract："We found higher frequencies of somatic alterations to driver genes that bulk studies indicate"。

## 能支持什麼、不能支持什麼

- **能：** 單細胞下，driver 層級的 clonal 比例與 bulk WES 一致〔論文〕；clone 數不是單純由細胞數決定〔論文〕（只舉 2 個例子，沒報統計量）。
- **不能：** panel 只含 driver，truncal 比例的分母是 driver 數（平均約 3–4 個），不能類比全部 SNV。clone 多由 CNV 分出，不是 SNV。
- 每腫瘤 clone 數與 driver 的 trunk／branch：Fig. 1c 有每例 phylogeny；文字沒列表。

## 可取得性（可再分析）

- Zenodo 10.5281/zenodo.17155593（processed H5＋腳本）；原始 BAM 在 EGA EGAS50000001351（限制取用）。24 個腫瘤，可算「driver truncal 比例 vs clone 數」，但只是 driver 層級。
