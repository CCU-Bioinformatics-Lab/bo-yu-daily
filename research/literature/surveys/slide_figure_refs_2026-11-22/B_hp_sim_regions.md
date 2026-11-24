# B：HP／long read、模擬 benchmark、模擬器流程、多區域取樣的論文示意圖（subagent 報告，2026-11-22）

subagent 摘要，不算證據。subagent 說圖說都從原文（PMC XML 或 PDF）核對；「已看圖」的三張圖檔下載在 session scratchpad（frankell_ed4.jpg、clairs_f2.png、hatchet_f6.png），主 agent 另外看過，見 summary.md。

| 概念 | 參考圖 | 圖說原文（subagent 引） | 可借 |
|---|---|---|---|
| HP 標記 | ClairS Nat Methods 2026 Fig 2b,2d（doi 10.1038/s41592-026-03152-4，已看圖） | "the tumor reads are then haplotagged to belong to either haplotype 1, 2 or unknown" | 灰 read 線＋彩點；HP1／unknown／HP2 三色框，紅點只在 HP1 |
| | Keskus 2025 Severus Fig 1a（doi 10.1038/s41587-025-02618-8） | "a phased VCF is then used to haplotag tumor and normal alignments. pat, paternal haplotype; mat, maternal haplotype" | |
| ref／alt 計數 | HATCHet Nat Commun 2020 Fig 6a（doi 10.1038/s41467-020-17967-y，已看圖） | "Reads with variant allele (red squares) and reference allele (gray squares) are used to estimate the VAF" | read 堆疊直接數紅格 |
| 模擬 benchmark | Frankell 2023 ED Fig 4（doi 10.1038/s41586-023-05783-5，已看圖） | "Benchmarking the new phylogenetic reconstruction method and comparison with existing approaches" | a–d 四步灰框 |
| | Salcedo 2020 SMC-Het Fig 2a（doi 10.1038/s41587-019-0364-z） | "For each of 30 tree topologies … 7-8 mistake scenarios (MS) were derived and scored" | 真值樹 vs 錯誤樹並排 |
| | Pairtree 2022 Fig 3 | "Benchmark performance on 576 simulated datasets. Simulations are grouped by number of subclones (rows)" | |
| 模擬器流程 | Frankell 2023 ED Fig 4a–d | a "Simulating tumour phylogenetic tree topology"；b "Simulating the evolution of somatic mutations and genetic alterations"；c "Simulating heterogeneous bulk tumour samples"；d "Simulating DNA sequencing data from bulk tumour samples" | c 的圓餅＋加 normal；d 的 Binomial |
| | Salcedo 2020 Fig 4a | "Tumor design. Simulation T2 with 55% purity … number of SNVs and SVs are shown for each node" | 節點上寫突變數 |
| 多區域 | Gerlinger 2012 NEJM Fig 2B–C | "The heat map indicates the presence of a mutation (gray) or its absence (dark blue) in each region. The color bars above the heat map indicate classification of mutations according to whether they are ubiquitous, shared … or unique to the region (private)" | 熱圖＋上方分類色條＋枝長樹 |
| | Jamal-Hanjani 2017 NEJM Fig 1B（PDF） | "Stars on the schematic chromosomes indicate mutations, where yellow represents clonal pregenome doubling mutations, pink represents clonal postgenome doubling mutations, and red represents subclonal mutations" | 星號顏色分 clonal／subclonal |
| | Pairtree Fig 1A–C | "Dashed vertical lines indicate when and where cancer samples were taken" | fish plot＋取樣線 |

未找到：Frankell 2023 的 region × mutation 熱圖；HapCUT2 無示意圖；WhatsHap、LongPhase 無 PMC 全文。
