# M19 第一手資料

- 題名：DeCiFering the elusive cancer cell fraction in tumor heterogeneity and evolution
- 作者：Gryte Satas, Simone Zaccaria, Mohammed El-Kebir, Benjamin J. Raphael
- 期刊：Cell Systems 12(10):1004–1018.e10，2021
- DOI：[10.1016/j.cels.2021.07.006](https://doi.org/10.1016/j.cels.2021.07.006)；PMID 34416171；PMC：PMC8542635（NIH 作者稿）
- bioRxiv 預印本：[10.1101/2021.02.27.429196](https://doi.org/10.1101/2021.02.27.429196)

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 用腳本轉成文字（章節、段落、表格、圖說；公式排版可能殘缺） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8542635&rettype=xml` |

- 沒有 PDF；沒讀補充圖（Figure S1–S4）。`fulltext.md` 只留本機（.gitignore 已擋）。
- PMC 授權欄：可做 text mining、合理使用。

## 程式

- https://github.com/raphael-group/decifer（BSD-3-Clause；Bioconda `decifer`）
- 模擬與前列腺癌處理後資料：https://github.com/raphael-group/decifer-data
