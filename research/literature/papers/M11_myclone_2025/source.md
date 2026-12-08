# M11 第一手資料

- 題名：MyClone: rapid and precise reconstruction of clonal population structures for tumors
- 作者：Qihan Guo, Dan Lv, Bo Lan, Haili Qian, Fei Ma, Ting Chen（清華大學；中國醫學科學院腫瘤醫院等）
- 期刊：BMC Bioinformatics 26(1):242，2025-10-08 出版；收稿 2024-12-31，接受 2025-08-13
- DOI：[10.1186/s12859-025-06252-8](https://doi.org/10.1186/s12859-025-06252-8)；PMC：PMC12506407

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-02 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 用腳本轉成文字：章節、段落、表格、圖說；LaTeX 外殼已去掉 | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12506407&rettype=xml` |

- 沒有 PDF：BMC／Springer 網頁對伺服器回機器人驗證，PMC 網頁回 reCAPTCHA；NCBI E-utilities 可以直接取 XML。
- 原始 XML 轉檔後刪掉（含全文，不能進公開 repo）；要重建就重跑上面的網址。`fulltext.md` 只留本機。
- 沒取得：圖檔、補充資料（Supplementary Material 1–4，含各圖的 Source data）。

## 程式

- https://github.com/Hansen0413/myclone-code（commit `a63e53f`，2026-08-05；Python；repo 沒有授權檔）
- Docker：https://hub.docker.com/r/hansen0413/myclone-code
- 2026-12-02 讀的副本在暫存區，重開機可能清掉；要重讀就重新 clone 上面的 commit。
