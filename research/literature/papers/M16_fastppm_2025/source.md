# M16 第一手資料

- 題名：Fast tumor phylogeny regression via tree-structured dual dynamic programming
- 作者：Henri Schmidt, Yuanyuan Qi, Benjamin J. Raphael, Mohammed El-Kebir
- 期刊：Bioinformatics 41(Supplement 1):i170，2025（ISMB 2025 proceedings）
- DOI：[10.1093/bioinformatics/btaf235](https://doi.org/10.1093/bioinformatics/btaf235)；PMID 40662808；PMC12261417

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 轉文字（章節、段落、表格、圖說） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12261417&rettype=xml` |

- 沒取得 supplementary（TSDDP 推導、PPLA、模擬方法、beta-binomial 實驗圖）。`fulltext.md` 只留本機。

## 程式與資料

- fastppm（C++，CLI＋Python 綁定，MIT）：https://github.com/elkebir-group/fastppm
- 實驗資料：https://github.com/elkebir-group/fastppm-data
- POP66 前處理資料：https://github.com/morrislab/crc-dtp-ith-analysis/
