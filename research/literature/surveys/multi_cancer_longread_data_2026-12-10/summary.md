# 多癌種資料與類 HG008 long read 資料盤點（2026-12-10）

問題（使用者 2026-12-10）：模擬參數不要只擬合 TRACERx（肺癌）；要更多癌種，並找類似 HG008 的 long read 腫瘤資料。
做法：網路搜尋＋掃實驗室共用硬碟。沒下載任何資料。

## A. 實驗室已有的 long read 腫瘤＋配對正常（不用重下載）

| 細胞株 | 癌種 | 平台 | 位置 |
|---|---|---|---|
| HCC1395 | 乳癌 | ONT 腫瘤＋正常 | `/big8_disk/Google_somatic_data/bams/HCC1395/` |
| HCC1937 | 乳癌（BRCA1） | ONT 腫瘤＋正常 | `/big8_disk/Google_somatic_data/bams/HCC1937/` |
| HCC1954 | 乳癌（HER2） | ONT 腫瘤＋正常 | `/big8_disk/Google_somatic_data/bams/HCC1954/` |
| H1437 | 肺腺癌 | ONT 腫瘤＋正常 | `/big8_disk/Google_somatic_data/bams/H1437/` |
| H2009 | 肺腺癌 | ONT 腫瘤＋正常 | `/big8_disk/Google_somatic_data/bams/H2009/` |
| Nature578 | 未確認 | ONT 腫瘤＋正常 | `/big8_disk/Google_somatic_data/bams/Nature578/` |
| Hs578T | 乳癌 | HiFi 腫瘤＋正常（只看到 .bai） | `/big8_disk/hung114/ONT_MRD/mrd/` |
| COLO829 | 黑色素瘤 | Clair 結果、benchmark VCF | `/big8_disk/sindian111/COLO829/` |
| HG008 | 胰臟癌 | ONT、PacBio | `/big8_disk/yungjen114/data/HG008/` |

- 已有體細胞變異結果：`/big8_disk/Somatic_calling/<株>/`（DeepSomatic、ClairS）。
- 這些株的公開來源是 CASTLE panel（Severus 論文），NCBI BioProject PRJNA1086849，ONT＋HiFi，開放下載。
- PRCGAP 各株結果（含 HG008、COLO829、H2009、HCC1937 等）在 `/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/`。
- 限制：除了 HG008（8 株單細胞 clone＋119 個單細胞），都沒有 clone 真值。可用來比 bulk 資料特徵（hVAF 分布、ρ、HP ref leak、共現），不能當樹的真值。
- GIAB HG009（PDAC 肝轉移）有初步定序，配對正常株仍在建立，沒看到 long read 或單細胞釋出。

## B. 病人腫瘤 long read

- Long-read POG（Cell Genomics 2024）：189 個腫瘤、41 位有 ONT 配對正常、多癌種；EGA EGAS00001001159，受控存取。
- Zeng 2025（Genome Research）：HBV 肝癌 5 位、42 個多區域 ONT 樣本。
- 已收錄：L01（6 個腫瘤 HiFi）、L02（HGSOC 32 位 ONT）、B01（黑色素瘤）。

## C. 多癌種樹與 clone 參數（short read，只用來取分布）

- PCAWG（Dentro 2021 Cell）：2,658 個腫瘤、38 癌種的 consensus subclonal architecture（群數、CCF、clonal 比例）。CliPP 網站另有 39 癌種逐樣本結果可下載（方法不同於 consensus）。
- TRACERx Renal：101 位腎癌、1,206 個區域的 clone 樹。
- TRACERx 421（肺癌，目前 diplosim 用的）。

## 來源
- https://pmc.ncbi.nlm.nih.gov/articles/PMC12483193/ （Severus、CASTLE、PRJNA1086849）
- https://pmc.ncbi.nlm.nih.gov/articles/PMC12267650/ （HG008 Scientific Data 2025）
- https://genome.cshlp.org/content/35/4/621 （COLO829 四中心 ONT/PacBio）
- https://pmc.ncbi.nlm.nih.gov/articles/PMC11605692 （Long-read POG）
- https://pmc.ncbi.nlm.nih.gov/articles/8054914 （PCAWG Dentro 2021）
- https://odin.mdacc.tmc.edu/~wwang7/CliPP_data_share/PCAWGdata.html （CliPP PCAWG 資料）
- https://genome.cshlp.org/content/35/4/599 （Zeng 2025 肝癌）
