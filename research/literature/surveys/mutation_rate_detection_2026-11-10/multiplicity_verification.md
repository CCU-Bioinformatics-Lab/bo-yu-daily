# 學習網站「從 multiplicity 定時間」章節：逐項核對原文（2026-11-10）

圖在 `../tumor_evolution_history_2026-11-05/site/ch_h.py`（章節 id `mtime`）。原文是本機全文快取 `../tumor_evolution_history_2026-11-05/fulltext_cache/`：E3-03／E7-01 = Gerstung 2020（[10.1038/s41586-019-1907-7](https://doi.org/10.1038/s41586-019-1907-7)），E3-04／E7-06 = Mitchell 2018（[10.1016/j.cell.2018.02.020](https://doi.org/10.1016/j.cell.2018.02.020)），E7-09 = Baker 2024 GRITIC（[10.1158/2159-8290.CD-23-1249](https://doi.org/10.1158/2159-8290.CD-23-1249)）。E7-03（López 2020）的數字取自既有卡片 `07_cn_wgd_timing.md`，這次沒有重新讀原文。

| 圖 | 元素 | 原文（節錄） | 位置 |
|---|---|---|---|
| 1–2 | gain 前的突變變成 2 份 | "any point mutation on this allele preceding the gain will subsequently be present on the two resulting allelic copies, unlike mutations succeeding the gain, or mutations on the other allele" | Gerstung, Results |
| 1 | VAF 1/3、2/3 | 由 3 份、purity 100% 推出，屬教科書層級的推論 | — |
| 2 | 公式 | "Copy number 2+1: T = 3n2/(2n2+n1)；2+2: T = 2n2/(2n2+n1)；2+0: T = 2n2/(2n2+n1)" | Gerstung, Methods "Timing of gains" |
| 2 | 星星數 5、15、20，T = 0.5 | 教學數字，代入原文公式可得 0.5 | — |
| 2 | 細胞株驗證 90.19% | 卡片 E7-03："WGD 前突變 90.19% 正確" | `07_cn_wgd_timing.md` |
| 2–5 | molecular time 的定義 | "The ratio of duplicated to non-duplicated mutations ... molecular time, which measures the time of occurrence relative to the total number of (clonal) mutations" | Gerstung, Results |
| 3 | 早 gain 幾乎沒有 2 份突變 | "there would be few, if any, co-amplified early clonal mutations if the gain had occurred right after fertilization, whereas a gain that happened towards the end ... many duplicated mutations" | Gerstung, Results |
| 4 | 四種標籤的定義 | "Mutations with f = 1 and m > 1 are denoted as 'early clonal' ... f = 1, m = 1 and C > 2 ... 'late clonal', if the minor copy number was 0, otherwise 'clonal' (unspecified)" | Gerstung, Methods "Timing of mutations" |
| 4 | 22／7／53／17 | "Out of the 47 million point mutations in 2,583 unique samples, 22% were early clonal, 7% late clonal, 53% unspecified clonal and 17% subclonal" | Gerstung, Results |
| 4 | driver 29／5／56／8；5,913 個 | "5,913 oncogenic point mutations ... 29% were early clonal, 5% late clonal, 56% unspecified clonal and 8% subclonal" | Gerstung, Results |
| 4 | TP53 12 倍、KRAS 8 倍 | "TP53 and KRAS are 12 and 8 times enriched in early clonal stages" | Gerstung, Results |
| 5 | 中位 0.60、IQR 0.10–0.87 | "median molecular time 0.60, interquartile range (IQR) 0.10–0.87" | Gerstung, Results |
| 5 | 膠質母細胞瘤前 10% | "these gains are consistently timed within the first 10% of molecular time"（卡片 E7-01：7、19、20 號） | Gerstung, Results |
| 5 | 肺癌、黑色素瘤、乳突狀腎癌在後段 | "in lung cancers, melanomas and papillary kidney cancers, gains arise towards the end of the molecular timescale"，原文沒有數字，所以圖中畫成虛線 | Gerstung, Results |
| 5 | 同步 gain 57%（468／815）、多 61% | "occurring in 57% (468 out of 815) of informative near-diploid tumours, 61% more frequently than expected by chance" | Gerstung, Results |
| 5 | 0 = 受精卵 | "Each timeline begins at the fertilized egg"；1 = clonal 突變累積完，是本站依「relative to the total number of (clonal) mutations」寫的〔推論〕 | Gerstung, Fig. 6 |
| 6 | CpG>TpG 當時鐘、快 1–10 倍 | "moderate increase (1–10 times, adding between 20 and 40% of mutations)" | Gerstung, Results |
| 6 | 5×、2.5×、7.5×；15 年 | "a typical increase of 5× ... 2.5× for brain cancers and ... 7.5× for ovarian cancer"；"rate accelerations spanning an interval of 15 years before diagnosis" | Gerstung, Methods |
| 6 | 20 倍下 WGD 仍在診斷前數年到十年以上 | "they occur several years and possibly even a decade or more before diagnosis ... even under a scenario of a CpG>TpG rate increase of 20-fold" | Gerstung, Results |
| 6 | 卵巢腺癌潛伏期 > 10 年 | "ovarian adenocarcinoma, which appears to have a median latency of more than 10 years" | Gerstung, Results |
| 6 | 30、48、51.4 歲 | 本站的教學計算：60 歲診斷，最後 15 年加速，T = 0.5。不是原文結果 | — |
| 7 | 87 突變／年（80–94）、標準差 17 | "estimated at 87 mutations/year (95% confidence interval [CI]: 80–94) ... between-patient standard deviation ... 17 mutations/year" | Mitchell, Results |
| 7 | 5q 上 2 份與 1 份 | "The estimated number of copies per cancer cell of each mutation in the duplicated region of 5q ... pre-duplication (green) or post-duplication (blue)" | Mitchell, Fig. 5B |
| 7 | 兒童或青少年、30–50 年 | "t(3;5) events occurred during childhood or adolescence for the majority of patients ... 30–50 years before the kidney cancer was diagnosed" | Mitchell, Results |
| 7 | 依固定速率 | "rests on the key inference that the mutation rate in our cohort is constant over time" | Mitchell, Discussion |
| 7 | 星星的位置（13 歲） | 示意，只代表「兒童或青少年」這個範圍 | — |
| 8 | 29.8% | "29.8% of the total posterior probability on gained segments in WGD tumors was on non-parsimonious route histories" | GRITIC, Results |
| 8 | loss 無法定量定時 | 卡片 E7-09 的「限制」 | `07_cn_wgd_timing.md` |
