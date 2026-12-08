# L01 Baker 2026 bioRxiv：6 個人類腫瘤（2 prostate、4 ovarian）的 PacBio HiFi bulk，用 DPClust 對 long-read SNV 分群

**結論：** 這是在已查來源內，唯一「人類腫瘤、long read SNV 計數直接進分群軟體」的研究〔論文全文〕。但它的目的是分類 tumor／non-tumor read，DPClust 只用來挑 clonal cluster 當訓練標籤；正文沒有報每個腫瘤的 cluster 數或 clonal SNV 比例〔論文全文〕。6 個腫瘤也太少，不能算相關。

## 逐字引句（〔論文全文〕）

- Results："We sequenced a cohort of two prostate and four ovarian tumors as well as corresponding matched adjacent normal tissue with PacBio HiFi sequencing."
- Methods（SNV subclonal clustering）："We use DPClust version 2.2.8 [34] to perform subclonal clustering on the somatic variants. Somatic variant calls and read counts were obtained from DeepSomatic calls on the long-read sequencing data. The copy number for DPClust was obtained from ASCAT calls on the long-read data."
- Methods："A cluster was identified as the clonal cluster if it had a cancer cell fraction (CCF) of between 0.9 and 1.1 and was assigned at least 30% of the somatic variants."
- Methods："For all samples, only SNVs with a PASS status for both DeepSomatic long-read variant calling and SAGE short-read variant calling were included in the set of SNVs that were clustered by DPClust."
- Methods："We obtained an average sequencing depth of 53.9× (SD = 4.4) for tumors and 27.2× (SD = 6.1) for matched normal samples on the PacBio long-reads."
- Discussion："We demonstrated ROCIT on a cohort of six tumors sequenced with PacBio HiFi technology."

## 能支持什麼、不能支持什麼

- **能：** long read bulk（HiFi 約 54×）的 SNV 計數可以直接跑 DPClust 分群〔論文〕；這是「long read 也能做 truncal 比例」的方法先例〔推論〕。
- **不能：** 沒有逐腫瘤的 cluster 數與 clonal 比例（正文）；「clonal cluster 至少占 30%」是作者設的篩選門檻，不是量測值〔論文〕。分群用的 SNV 要同時通過 short-read SAGE，不是純 long read〔論文〕。n = 6，即使拿到數字也只能描述，不能做 Spearman〔推論〕。
- 腫瘤 purity：prostate A 42%、B 51%（ASCAT）〔論文〕。

## 可取得性

- 全文 CC BY。補充 PDF（Supplementary Table 1–7）2026-11-30 沒取得（PMC 驗證頁、Europe PMC 500）。分析程式 repo 沒有 DPClust 結果檔。原始 HiFi 資料：正文只寫 Code Availability，沒找到資料存取段落（在全文 XML、關鍵字 "availability" 內）。
