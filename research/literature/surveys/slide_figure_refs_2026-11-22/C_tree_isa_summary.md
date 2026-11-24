# C：樹與細胞族群、ISA、難點總覽、多棵樹的論文示意圖（subagent 報告，2026-11-22）

subagent 摘要，不算證據；圖說由 subagent 從 PMC XML（NCBI efetch）抓取，主 agent 未逐字核對；視覺元素多為依圖說推論，沒看圖檔。

| 概念 | 參考圖 | 圖說原文（subagent 引） | 可借 |
|---|---|---|---|
| 樹＋族群 | Miller 2016 fishplot Fig 1（PMC5100182） | "Visualizing tumor evolution with the fishplot package… A case of primary and relapsed AML" | 子 clone 從母 clone 內長出的巢狀色塊 |
| | Lavikka 2025 Jellyfish Fig 1b–c（PMC11897425） | "The columns (ranks) in this plot correspond to treatment stages" | 每欄一時間點 |
| | Jahn 2016 SCITE Fig 1a（PMC4858868） | "time progressing downwards. Stars denote new mutations leading to subclone expansion… gray discs on the bottom denote single cells" | 星號＝新突變 |
| ISA 與違反 | Kuipers 2017 Genome Res Fig 1（PMC5668945） | "The mutation indicated by the red diamond occurs in parallel in two different lineages… orange circle is lost in the left branch due to a loss of heterozygosity" | 一突變一形狀 |
| | Kuipers 2017 Fig 4A–C | "(left) No recurrent mutations; (middle) parallel mutation… M3 and M3′… (right) lost mutation" | 三欄對照＋0/1 矩陣紅格 |
| | SCITE Fig 1b–c | "Binary genealogical tree… An empty disc represents a normal somatic cell"；"Binary mutation matrix" | |
| 難點總覽 | Tarabichi 2021 Fig 1（PMC7867630） | "False positive SNVs or inaccurate CNAs can cause spurious superclonal clusters (i.e. with CCF>1"；1a "two subclones at 50% (purple) and 25% (yellow) CCF" | 流程橫排、每步掛問題標記 |
| | Schwartz & Schäffer 2017 Fig 2（PMC5886015） | "observed clones (blue lines) and computationally inferred intermediate states (red lines)" | 真樹在左、往右每棵多一種錯 |
| 一組樹 | Baciu-Drăgan 2024 oncotree2vec Fig 1（PMC11211817） | "the first cluster contains trees 3, 7, 8, 2 and 9, which share a direct edge" | 小樹縮圖按群排 |
| | OncotreeVIS Fig 1b,1d（PMC12596139） | "Mutation trees displayed side by side, grouped by a given clustering" | |
| | Tomlinson & Oesper 2019 Fig 1,4（PMC6927103） | "each ancestry graph spanning tree that adheres to the sum condition is a candidate clonal tree, two of which are shown"；"Shallow, wide trees yield better reconstructions" | |

更正：Jellyfish 工具論文是 Lavikka 2025 Bioinformatics；手繪原版 Lahtinen 2023 Cancer Cell 未讀。未核對：Smith 2017 E-scape（付費牆）。SiFit 沒有 ISA 示意圖。「每種樹形一個小圖示＋棵數」在三篇圖說沒找到，需自行設計。
