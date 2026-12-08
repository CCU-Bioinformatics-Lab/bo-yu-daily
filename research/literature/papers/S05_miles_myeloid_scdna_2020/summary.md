# S05 Miles 2020 Nature：146 個樣本／123 位病人（CH、MPN、AML）的 Tapestri 單細胞突變

**結論：** clone 數從 CH → MPN → AML 增加；但 AML 的 clone 多樣性增加時，最大 clone 內的突變數沒有差別〔論文全文〕。這和 TRACERx421 再分析「clonal 絕對數幾乎不變，比例下降主要來自 subclone 多」同方向〔推論〕。只測 driver panel，不是全部 SNV。

## 逐字引句（〔論文全文〕）

- Summary："bulk sequencing ... cannot distinguish which mutations occur in the same clone(s), accurately measure clonal complexity, or definitively elucidate mutational order."；"We found AML is dominated by a small number of clones"。
- Results："We observed a significant increase in clone number in AML compared to MPN or CH (Figure 1C ...) with the highest number of clones in FLT3-mutant AML samples"。
- Results："This increased clonal diversity in AML did not coincide with difference in the number of mutations within the largest clone (Extended Figure 2B–C). These data suggest that increased mutational burden within a clone is not the primary driver of clonal dominance."
- Results："ScDNA-seq further identified rare mutations not present in bulk sequencing, which had significantly lower VAF than mutations found in bulk sequencing"。

## 能支持什麼、不能支持什麼

- **能：** 單細胞層級下，clone 多不代表主 clone 帶的突變少〔論文〕；bulk 漏掉低頻突變〔論文〕。
- **不能：** panel 是 31 個常見突變基因（"custom amplicon panel covering 31 frequently mutated genes"）、每人 ≥3 個突變占 80%，「truncal 比例」在這裡等於 driver 數比例，不能類比全基因組 SNV。「最大 clone」不等於 trunk。血液腫瘤，和實體腫瘤取樣不同。
- 每病人 clone 數與每 clone 突變：processed data 在 GitHub（見下）。

## 可取得性（可再分析）

- github.com/bowmanr/scDNA_myeloid（"All scripts and processed data files"）；原始 loom／FASTQ 在 dbGaP phs002049.v1.p1（要申請）。
