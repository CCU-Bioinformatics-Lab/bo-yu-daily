# 線 D：long read 腫瘤研究裡的 truncal 比例 vs clone 數（2026-11-30）

**問題：** long read（PacBio HiFi、ONT）腫瘤研究有沒有人量過 truncal（clonal）SNV 比例和 subclone 數的關係？沒有的話，有沒有公開、免申請、多腫瘤的 long read 資料可以自己算？
接續：`../truncal_vs_subclones_2026-11-28/summary.md`、`../truncal_vs_subclones_sc_2026-11-28/summary.md`、`../truncal_fraction_sc_longread_2026-11-27/longread_search_2026-11-27.md`。S02（B2905 小鼠）、HG008、11-27 已讀的 ROCIT 正文、Sakamoto 2022、McAuley 2025、LongPhase-TO、scNanoSeq、Long-Read POG 不重做。
會議依據：`meeting_record/2026_11_25_meeting_summary.md`（Q2、Q4）。

## 結論

1. **在已查來源內，沒有 long read 研究直接量過「truncal SNV 比例 vs clone 數」。** 人類多腫瘤 long read 研究的 clonal 分析多半用 short read；long read 只用在 SV、phasing、methylation〔論文〕。
2. **最接近的 long read 例子是 ROCIT（L01）：** 6 個腫瘤、HiFi 約 54×，SNV 計數直接跑 DPClust；但正文沒報每個腫瘤的 cluster 數與 clonal 比例，補充表沒取得，n = 6 也不夠算相關〔論文〕〔推論〕。
3. **有一篇混合研究報了同方向的關係，但不是 long read 的證據：** Diaz 2026（L02，卵巢癌 32 位病人）寫 "very strong correlation between clone count and subclonal SV percentage"；clone 數和 subclonal 分類都來自 Illumina 短讀，對象是 SV，ONT 只做 5 個腫瘤的 SV 驗證〔論文〕。
4. **沒有可再分析的資料。** 在已查來源內，沒找到公開、免申請、多腫瘤、每個腫瘤都有 long read 推得的 truncal 比例與 clone 數的資料集。所以沒做再分析、沒下載資料到 `benchmark_data/`〔推論〕。
5. **對研究的意義：** long read 目前不能當這個相關的獨立第三類證據（short read bulk、單細胞 panel 之外）。要 long read 的版本，只能用自己的資料（HG008 單一腫瘤）或模擬＋同一套重建〔推論〕。

## 逐篇表格

| # | 論文 | 讀了什麼 | long read？ | 腫瘤數 | 有 truncal 比例＋clone 數？ | 目錄／處理 |
|---|---|---|---|---|---|---|
| 1 | Baker 2026 bioRxiv（ROCIT），10.64898/2026.03.03.709085 | 全文（CC BY） | 是，HiFi | 6（2 prostate、4 ovarian） | 有分群（DPClust），正文沒報逐腫瘤數字；補充表沒取得 | `L01_baker_rocit_hifi_2026/` |
| 2 | Diaz 2026 J Transl Med（HGSOC 復發），10.1186/s12967-026-07951-3 | 全文＋補充 xlsx 表頭與 ST.13 | 部分：clonality 用 Illumina；ONT 只 5 個腫瘤做 SV | 32 位病人、約 70 個腫瘤 | SV：clone 數＋subclonal %（作者說強相關）；SNV：每病人 cluster 突變數，沒有 DCF，不能定 truncal | `L02_diaz_hgsoc_recurrence_ont_2026/` |
| 3 | Zhao 2026 Adv Sci（肉瘤 PDX biobank），10.1002/advs.78200 | 全文關鍵字掃描 | ONT 只驗證 1 對 PDX 的 ecDNA；clonality 用 WES／WGS＋PyClone-VI | 132 位病人 | 只報 patient→PDX 的 clonal／subclonal 保留比例 | 不建；long read 沒用在 clonality |
| 4 | 2026 Genome Med（TNBC geospatial），PMC13474512 | 全文關鍵字掃描 | 否（全文沒有 nanopore／PacBio／long-read） | — | — | 不建；不是 long read |
| 5 | Black 2025 Genome Res（CLL long-read scRNA），10.1101/gr.279049.124 | 全文關鍵字掃描 | long-read scRNA 只做 genotyping；clone 由 WES＋PyClone-VI 定 | 少數病人 | 沒有逐腫瘤 truncal 比例 | 不建；clone 結構來自短讀 WES |
| 6 | LACHESIS 2026 bioRxiv，10.64898/2026.07.24.740074 | 全文（WebFetch） | 否 | 212 | 有 clonal／subclonal 分類函式，沒報逐腫瘤比例；資料在 EGA | 不建；短讀且受控資料 |
| 7 | Grabek 2026 Blood Adv（LOTR-seq），10.1182/bloodadvances.2025018902 | 摘要 | long-read cDNA genotyping（30 基因） | 8 CP-MPN＋4 post-MPN AML | 只有 panel 位點 | 不建；transcript panel，不是全基因組 SNV |
| 8 | Lin 2026 Adv Sci（HCC 個人化組裝），10.1002/advs.76856 | 摘要 | 是（HiFi＋UL-ONT＋Hi-C） | 1 位病人 | 沒有 | 不建；單一腫瘤 |
| 9 | 2026 Science（L1 retrotransposition），10.1126/science.aee4513 | 摘要（Europe PMC 無全文） | 是 | 10（long read） | 摘要只講 L1 事件的 molecular timing | 不建；主題是 L1，不是 SNV clonality |
| 10 | 2026 Cell（near-T2T melanoma），10.1016/j.cell.2026.09.033 | 摘要 | 是 | 1 | — | 不建；單一腫瘤（COLO829 系列，CLAUDE.md 註明先不分享、實驗已結束） |
| 11 | Smith 2026 bioRxiv（小鼠骨肉瘤），10.64898/2026.04.27.721100 | 摘要 | long read 只驗證 Myc 擴增 | 24 隻小鼠、35 樣本 | 摘要沒有 | 不建；小鼠，long read 不用在 SNV |
| 12 | 2023 bioRxiv（骨肉瘤多區域，"Mechanisms underpinning osteosarcoma genome complexity and evolution"），10.1101/2023.12.29.573403 | 摘要 | 摘要只寫 multi-region WGS | — | 摘要沒有 | 不建；摘要沒提 long read 做 SNV clonality |
| 13 | 2025 J Mol Diagn（myeloid 26 位，long-read ChromoSeq 評估），10.1016/j.jmoldx.2025.09.001 | 摘要 | 是（ONT＋PacBio） | 26 | 沒有；是臨床 targeted 分析的 recall／precision | 不建；不是 clonality 研究 |
| 14 | SAVANA 2025 Nat Methods，10.1038/s41592-025-02708-0 | 搜尋摘要 | 是（ONT） | 99 對 | 只有 purity／ploidy、SV、CNA | 不建；沒有 SNV clonality |
| 15 | Mesothelioma "Genomic Entropy" 2026 預印本，10.21203/rs.3.rs-8874509/v1 | 摘要 | 否（WES） | 277 | 有樹形熵，可能有 clone 結構 | 不建；不是 long read（可給 short-read 線參考） |
| 16 | SCOUT 2026 bioRxiv，10.64898/2026.06.09.731105 | 摘要 | 否，模擬 | >200 合成樣本 | — | 不建；模擬資料，且 SCOUT 在使用者排除清單 |
| 17 | 其他：MiNEN（panel）、HPV HNSCC（短讀 WGS）、CRC short vs long 比較、janus（SV caller）、HG002 subclonal（正常細胞）、LongSom（scRNA）| 摘要或搜尋摘要 | 部分是 | — | 沒有 | 不建；主題不符或不是腫瘤 SNV clonality |

## 搜尋紀錄（2026-11-30）

**Europe PMC REST（search，含 MED、PMC、PPR 預印本）：**
1. `("long-read" OR nanopore OR "HiFi" OR "PacBio") AND (subclonal OR "clonal evolution" OR phylogen*) AND (tumor OR tumour OR cancer) AND (somatic) AND PUB_YEAR:[2022 TO 2026]`（1,158 筆，看前 25）
2. `("long-read" OR nanopore OR HiFi) AND ("multi-region" OR multiregion OR "multiple regions") AND (tumor OR tumour OR cancer) AND (clonal OR subclonal)`（214 筆，看前 25）
3. `"single-cell" AND (nanopore OR "long-read") AND "whole-genome" AND (tumor OR cancer) AND (phylogeny OR phylogenetic OR clonal)`（1,255 筆，看前 25）
4. `TITLE_ABS:("long-read" OR nanopore OR HiFi) AND TITLE_ABS:("clonal evolution" OR "tumor evolution" OR "tumour evolution" OR "subclonal architecture" OR "clonal architecture")`（38 筆，全看）
5. `(nanopore OR "long-read") AND ("cancer cell fraction" OR CCF) AND (PyClone OR DPClust OR CONIPHER OR PhyClone OR SciClone OR MOBSTER)`（23 筆，全看）
6. `SRC:PPR AND ("long-read" OR nanopore OR HiFi) AND (tumor OR tumour OR cancer) AND (subclonal OR "clonal architecture" OR phylogeny) AND FIRST_PDATE:[2024-01-01 TO 2026-11-30]`（73 筆，看前 30）
7. `("long-read" OR nanopore OR "PacBio") AND (tumor OR cancer) AND ("clonal mutations" OR "truncal mutations" OR "clonal SNVs" OR "subclonal SNVs")`（130 筆，看前 30）
8. `(SMOOTH-seq OR "scHiFi" OR "single-cell long-read genome" OR ...)`（雜訊多，前 20 只有 SMOOTH-seq 2021，細胞株方法）
9. `("long-read" OR nanopore OR HiFi) AND (leukemia OR lymphoma OR myeloma OR CLL) AND (subclonal OR "clonal evolution") AND (whole-genome)`（505 筆，看前 20）
10. `("long-read" OR nanopore OR HiFi) AND (metastases OR autopsy OR "multi-site" OR multisite) AND (phylogeny OR phylogenetic OR "clonal evolution") AND (tumor OR cancer)`（475 筆，看前 20）

**WebSearch（extended 為主；bioRxiv 結果也從這裡來）：**
- long-read sequencing tumor cohort clonal subclonal SNV phylogeny nanopore patients 2026
- long-read whole genome sequencing tumor-normal cohort subclonal ... SMaHT OR "St. Jude" OR pediatric
- haplotype-resolved somatic mutations long-read multiple tumors phylogenetic tree clonal subclonal patients PacBio HiFi
- single-cell long-read whole genome sequencing cancer cells somatic SNV lineage tree nanopore OR HiFi 2025 2026 bioRxiv
- multi-region nanopore OR "long-read" sequencing tumor evolution patients clonal phylogeny glioma OR osteosarcoma OR neuroblastoma OR breast OR prostate
- bioRxiv 2026 nanopore whole-genome sequencing tumour evolution clonal SNVs phylogenetic reconstruction cohort haplotype-resolved subclones
- PacBio HiFi tumor-normal whole genome cohort 2026 subclonal reconstruction PyClone OR DPClust
- SAVANA nanopore 99 tumour-normal pairs（standard）

**沒找到的（L5 寫法）：**
- 在 Europe PMC（查詢 1–7、9、10）與 WebSearch（上列 8 組），2026-11-30 搜尋：沒找到人類多腫瘤、用 long read SNV 推 clone 結構、並逐腫瘤報 truncal 比例與 clone 數的研究。
- 同上來源，用 multi-region＋long-read 關鍵字：沒找到 long read 多區域腫瘤演化樹研究（HBV HCC multisite 是 SV，且在排除清單 B06）。
- 同上來源，用 single-cell＋long-read＋whole-genome 關鍵字：沒找到腫瘤單細胞 long read 全基因組 SNV 演化樹研究（S02 是 single-cell-derived sublines，已建檔）。
- 同上來源，用 SMaHT、St. Jude 關鍵字：沒找到已發表的 long read 腫瘤 clonality 結果。
- 同上來源，用 leukemia／myeloma／CLL＋long-read：只找到 targeted 或 scRNA genotyping，沒找到全基因組 SNV clonality。

## 可再分析的資料清單

| 資料 | long read？ | 是否公開免申請 | 有每腫瘤 truncal 比例＋clone 數？ | 判斷 |
|---|---|---|---|---|
| ROCIT（L01）補充表 | 是 | 補充 PDF 應公開（CC BY），2026-11-30 下載失敗 | 未知；n = 6 | 不做：拿不到，且 n 太小 |
| Diaz 2026（L02）Additional File 1 ST.13 | 否（clonality 用短讀） | 是（Springer ESM） | SV 每腫瘤可算；SNV 沒 DCF，不能定 truncal | 不做：不符 long read 條件；SV 的相關作者已報 |
| Long-Read POG（O'Neill 2024） | 是 | 原始資料受控（EGA） | 沒有 clonality | 不做 |
| SAVANA 99 對 | 是 | 原始資料多為受控 | 沒有 SNV clonality | 不做 |

## 未做的事和原因

- **沒做再分析：** 沒有符合「long read、多腫瘤、公開免申請、每腫瘤有 truncal 比例與 clone 數」的資料。分組與門檻因此沒有預先寫定，`lab_report/sim_vs_real/2026-11-30_*` 沒建。
- **ROCIT 補充表沒讀：** PMC 有瀏覽器驗證頁，Europe PMC supplementaryFiles 回 HTTP 500，bioRxiv 的 media URL 404。可請使用者用瀏覽器下載 `NIHPP2026.03.03.709085v1-supplement-1.pdf`（243 KB）再看。
- **Diaz 2026 Supplementary Fig. 7（相關係數數值）沒讀：** 在 Additional File 2（docx），沒下載。
- **SRA PRJNA1214483 狀態沒核對：** 即使公開，clonality 仍要用短讀重算，不符本線條件。
- **L1 Science 2026、骨肉瘤 2023、肉瘤 PDX 的補充表沒看。**
- **沒用 bioRxiv 自己的搜尋介面：** bioRxiv 結果只從 WebSearch 與 Europe PMC PPR 來源取得。

## 要主 agent 加的索引列（本線沒改索引檔）

- `research/index.md`「論文」：
  - `L01_baker_rocit_hifi_2026/`：6 個人類腫瘤 HiFi bulk，DPClust 分群 long-read SNV；正文沒報逐腫瘤 clonal 比例。關鍵字：long read、HiFi、DPClust、clonal cluster、methylation read classification。
  - `L02_diaz_hgsoc_recurrence_ont_2026/`：32 位 HGSOC 原發＋復發，clone 數和 subclonal SV % 強相關（短讀分群），ONT 只 5 個腫瘤做 SV。關鍵字：ovarian、recurrence、SVclone、DeCiFer、ultra-long ONT。
- `research/index.md`「調查」：`surveys/truncal_vs_subclones_longread_2026-11-30/laneD_longread.md`：long read 線，沒找到直接量測或可再分析資料。
- `research/findings.md`「truncal 比例 vs clone 數」問題下加一句：long read 來源在已查範圍內沒有直接量測或可算資料（連到 laneD_longread.md）；L02 是短讀 SV 的同方向報告。
- `lab_report/INDEX.md`、`tools/README.md`：不用加（沒有新實驗、沒有新腳本）。
