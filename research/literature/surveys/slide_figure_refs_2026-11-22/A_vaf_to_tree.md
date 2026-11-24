# A：reads → VAF → CCF → 分群 → 建樹 的論文示意圖（subagent 報告，2026-11-22）

subagent 摘要，不算證據；圖說原文由 subagent 從 PMC 讀出，主 agent 未逐字核對；只讀到圖說，沒看到圖片。

| 概念 | 參考圖 | 圖說原文（subagent 引） | 可借 |
|---|---|---|---|
| reads → VAF | Tarabichi 2021 Nat Methods Fig 1b（PMC7867630） | "somatic mutations are called from aligned reads" | read 橫條＋色點 |
| | Deshwar 2015 PhyloWGS Fig 1(i)(ii)（doi 10.1186/s13059-015-0602-8） | "Tumor composition over time (i), the resulting distribution of variant allele frequencies (VAFs) (ii)" | 左細胞、右直方圖 |
| VAF→CCF | Tarabichi Fig 1c–d | "CNAs are used to translate the measured SNV VAF to a CCF/CP estimate" | |
| | PhyloWGS Fig 2 | "the second peak is caused by the amplification"（內文） | 擴增造成假峰 |
| | SciClone Miller 2014 Fig 1d（doi 10.1371/journal.pcbi.1003665） | "clusters centered at VAF 31% and 62% … single-copy amplification" | 依 CN 分欄 VAF 密度 |
| 分群 | PhyloWGS Fig 1(iii) | "successful inference of the VAF clusters" | 直方圖疊彩色曲線 |
| | SciClone Fig 1c | "Three mutation clusters (green, dark orange, and blue)" | VAF×depth 散點 |
| | Tarabichi Fig 2a | "Circles indicate clone clusters, while the red background shows SNV density" | |
| 排樹 | Pradhan & El-Kebir 2019 AMB Fig 2（doi 10.1186/s13015-019-0155-6） | "only trees T1, T2 and T3 satisfy the sum condition (SC), whereas trees T4, T5 and T6 violate (SC)" | 一列小樹打 ✓／✗ |
| | Pairtree Wintersinger 2022 Fig 1B–C（doi 10.1158/2643-3230.BCD-21-0092） | "Bar length indicates the subclonal frequency" | 樹旁 CCF 橫條 |
| 不確定、退化 | Pradhan Fig 1 | "Typically, an input frequency matrix admits multiple distinct solutions" | |
| | Pradhan Fig 5 | "Long-read sequencing reduces the size of the solution space" | 與 HP／long read 相關 |
| | SciClone Fig 2b | "overlapping clusters … more ambiguous (57.8%)" | 兩峰重疊 |
| 多區域刪樹 | Tarabichi Fig 2b | "Looking only at samples a and c, mutations from the purple cluster appear clonal. However, it is absent in sample (b)" | 雙樣本散點＋樹 |
| | Pairtree Fig 6 | "Consensus graphs are shown for variable numbers of samples, ranging from a single sample to all 90" | |
| | Gerlinger 2012 NEJM Fig 2B–C | "presence of a mutation (gray) or its absence (dark blue)"；"Branch lengths are proportional to the number of nonsynonymous mutations" | 有無熱圖＋枝長樹 |

未核對：PyClone 2014、CONIPHER 2024、McGranahan & Swanton 2017、Jamal-Hanjani 2017（無 PMC 全文）。
共通畫法：每個 clone 固定一色從頭用到尾；圓圈大小＝CCF；細胞組成與數據圖左右並排；文字只用 a／b／c 標籤。
