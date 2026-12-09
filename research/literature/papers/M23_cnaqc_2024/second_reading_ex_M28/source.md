# M28 第一手資料

## 版本說明（先讀）

使用者給的題名「Integrated quality control of allele-specific copy numbers, mutations and tumour purity from cancer whole genome sequencing assays」是 bioRxiv 預印本 **10.1101/2021.02.13.429885** 的 v2（2021-10-21）與 v3（2022-03-09）題名，第一作者 Jacob Househam（Caravagna lab）。同一預印本的版本演變（bioRxiv API 查得，2026-12-09）：

| 版本 | 日期 | 題名 | 作者 |
|---|---|---|---|
| v1 | 2021-02-15 | A fully automated approach for quality control of cancer mutations in the era of high-resolution whole genome sequencing | Househam, Cross, Caravagna |
| v2 | 2021-10-21 | Integrated quality control of allele-specific copy numbers, mutations and tumour purity … | Househam, Bergamin, Milite, Cross, Caravagna |
| v3 | 2022-03-09 | 同 v2 | Househam, Bergamin, Milite, Calonaci, Antonello, Williams, Cross, Caravagna |
| v4 | 2023-05-17 | Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing | Antonello, Bergamin, Calonaci, Househam, Milite, Williams, Anselmi, d'Onofrio, Sundaram … |

本目錄的 `fulltext.md` 用的是**期刊版**（v4 之後正式發表），方法同為 CNAqc：

- 題名：Computational validation of clonal and subclonal copy number alterations from bulk tumor sequencing using CNAqc
- 作者：Alice Antonello, Riccardo Bergamin, Nicola Calonaci, Jacob Househam, Salvatore Milite, Marc J. Williams, Fabio Anselmi, Alberto d'Onofrio, Vasavi Sundaram, Alona Sosinsky, William C. H. Cross, Giulio Caravagna（共 12 人）
- 期刊：Genome Biology 25:38，2024（2024-01-31）
- DOI：[10.1186/s13059-024-03170-5](https://doi.org/10.1186/s13059-024-03170-5)；PMC：PMC10832148；預印本 DOI：10.1101/2021.02.13.429885

v2／v3 預印本全文沒有取得（期刊版已涵蓋同一方法；預印本 v2／v3 的內容與期刊版的差異沒有比對）。

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | 期刊版 PMC JATS XML 用腳本轉成文字（摘要、正文、Methods、圖說） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10832148&rettype=xml` |

- 沒有 PDF；Additional file 1（補充圖 S1–S29）沒取得。`fulltext.md` 只留本機。

## 程式

- CNAqc（R 套件，開源）：https://caravagnalab.github.io/CNAqc/（[L.381]）
