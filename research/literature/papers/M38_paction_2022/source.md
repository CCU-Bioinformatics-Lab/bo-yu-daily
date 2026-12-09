# M38 第一手資料

## 期刊版

- 題名：Parsimonious Clone Tree Integration in cancer
- 作者：Palash Sashittal, Simone Zaccaria, Mohammed El-Kebir
- 期刊：Algorithms for Molecular Biology 17:3，2022
- DOI：[10.1186/s13015-022-00209-9](https://doi.org/10.1186/s13015-022-00209-9)；PMID：35282838；PMC：PMC8919608

## 會議版（合在本目錄）

- 題名：Parsimonious Clone Tree Reconciliation in Cancer
- 同作者；WABI 2021，LIPIcs vol. 201, paper 9
- DOI：[10.4230/LIPIcs.WABI.2021.9](https://doi.org/10.4230/LIPIcs.WABI.2021.9)

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` 第 1–114 行 | 期刊版：PMC JATS XML 用腳本轉成文字；嵌入的 LaTeX 公式碼已刪 | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8919608&rettype=xml` |
| `fulltext.md` 第 118 行起 | 會議版：PDF 經 `pdftotext -layout` 轉文字（分欄、公式排版會亂） | `https://drops.dagstuhl.de/storage/00lipics/lipics-vol201-wabi2021/LIPIcs.WABI.2021.9/LIPIcs.WABI.2021.9.pdf` |
| `wabi2021.pdf` | 會議版 PDF（CC BY 4.0；`.gitignore` 擋 PDF） | 同上 |

- 期刊版 Additional file 1（證明、MILP 細節、模擬與真實資料處理）沒取得。`fulltext.md` 只留本機。
- 兩版問題名稱不同：會議版叫 reconciliation（PCR／PCTR），期刊版叫 integration（PCI／PCTI），內容相同方向。

## 程式

- https://github.com/elkebir-group/paction（Python；MILP 用 Gurobi 9.1，需要授權）
