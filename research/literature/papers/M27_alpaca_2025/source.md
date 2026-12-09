# M27 第一手資料

- 題名：Clone copy number diversity is linked to survival in lung cancer
- 作者：Piotr Pawlik, Kristiana Grigoriadis, Abigail Bunkum, Helena Coggan, Alexander M. Frankell, Carlos Martinez-Ruiz, Takahiro Karasaki, Ariana Huebner …（TRACERx Consortium）, Charles Swanton, Nicholas McGranahan
- 期刊：Nature 646(8083):190–197，2025（2025-08-13 線上）
- DOI：[10.1038/s41586-025-09398-w](https://doi.org/10.1038/s41586-025-09398-w)；PMID：40804524；PMC：PMC12488491
- 方法名 ALPACA（ALlele-specific Phylogenetic Analysis of Copy number Alterations）

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 用腳本轉成文字（摘要、正文、Methods、圖說、Extended Data 圖說） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12488491&rettype=xml` |

- 沒有 PDF；Supplementary Information（MILP 細節、模型選擇、SNV 突變率模擬）沒取得。`fulltext.md` 只留本機。

## 程式

- 模型：https://github.com/McGranahanLab/ALPACA-model
- 重現論文圖：https://github.com/McGranahanLab/ALPACA-paper
- 端到端流程：https://github.com/McGranahanLab/ALPACA-pipeline（[L.401]）
- 求解器用 gurobipy（商業授權）[L.127]
