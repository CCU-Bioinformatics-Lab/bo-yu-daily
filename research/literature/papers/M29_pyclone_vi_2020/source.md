# M29 第一手資料

- 題名：PyClone-VI: scalable inference of clonal population structures using whole genome data
- 作者：Sierra Gillis, Andrew Roth
- 期刊：BMC Bioinformatics 21:571，2020
- DOI：[10.1186/s12859-020-03919-2](https://doi.org/10.1186/s12859-020-03919-2)；PMID：33302872；PMC：PMC7730797
- 預印本：bioRxiv 10.1101/2020.08.31.276212

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 用腳本轉成文字（章節、段落、圖說；LaTeX 公式碼已移除，只留 MathML 文字，公式符號可能黏在一起） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=7730797&rettype=xml` |

- 已讀全文。沒有 PDF；沒取得 Additional file 1–4（補充表格與圖）。`fulltext.md` 只留本機。

## 程式

- https://github.com/Roth-Lab/pyclone-vi（GPL v3；`pip`／bioconda 可裝）
- CLI 重點（2026-12-09 查 README 與 `pyclone_vi/cli.py`）：`-c` 群數上限、`-d binomial|beta-binomial`、`--precision`（beta-binomial 精度，預設 200，固定不估）、`-g` 格點數（預設 100）、`--mix-weight-prior`（Dirichlet α，預設 1.0）、`-r` 隨機重啟數。
