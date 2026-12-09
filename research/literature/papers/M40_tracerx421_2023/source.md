# M40 第一手資料

- 題名：The evolution of lung cancer and impact of subclonal selection in TRACERx
- 作者：Alexander M. Frankell, Michelle Dietzen, Maise Al Bakir, Emilia L. Lim, Takahiro Karasaki, Sophia Ward …（共 362 位作者與團體）… Charles Swanton；TRACERx Consortium
- 期刊：Nature 616(7957):525–533，2023
- DOI：[10.1038/s41586-023-05783-5](https://doi.org/10.1038/s41586-023-05783-5)；PMID：37046096；PMC：PMC10115649

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 用腳本轉成文字（章節、段落、表格、圖說；去掉內嵌 LaTeX 數式原始碼） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10115649&rettype=xml` |

- 沒讀 Supplementary Information、Supplementary Note（CONIPHER 基準測試細節）、Extended Data 圖本身（只有圖說）。
- `fulltext.md` 只留本機。

## 資料與程式

- 處理後表格（Zenodo 7822002）已有本機共用副本（只讀）：`/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/extracted/figurecode/data/`，含 401 棵真實樹（`20221109_TRACERx421_phylogenetic_trees.rds`）、每腫瘤演化指標（`20221110_TRACERx421_evolutionary_metrics.tsv`）、500 個模擬腫瘤與其樹（`20221109_TRACERx421_500_simulated_TRACERx_tumours.fst`、`20221109_TRACERx421_simulated_trees.table.tsv`）。已用過的報告：`lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/`、`2026-11-30_truncal_vs_treeshape/`。
- 模擬框架：https://github.com/zaccaria-lab/TRACERx_simulation_tool
- ParallelGDDetect：https://github.com/amf71/ParallelGDDetect；cloneMap：https://github.com/amf71/cloneMap
