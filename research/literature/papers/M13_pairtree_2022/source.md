# M13 第一手資料

同一作品三個版本，合在本目錄。

| 版本 | 題名 | 作者 | 出處 | 識別碼 |
|---|---|---|---|---|
| 期刊版（主要） | Reconstructing Complex Cancer Evolutionary Histories from Multiple Bulk DNA Samples Using Pairtree | Jeff A. Wintersinger, Stephanie M. Dobson, Ethan Kulman, Lincoln D. Stein, John E. Dick, Quaid Morris | Blood Cancer Discovery 3(3):208–219，2022 | DOI [10.1158/2643-3230.BCD-21-0092](https://doi.org/10.1158/2643-3230.BCD-21-0092)；PMID 35247876；PMC9780082 |
| 預印本 | Pairtree: fast reconstruction of cancer evolutionary history using pairwise mutation relationships | Wintersinger, Dobson, Dick, Morris | bioRxiv，2020-11-08 | DOI [10.1101/2020.11.06.372219](https://doi.org/10.1101/2020.11.06.372219) |
| 使用流程 | Reconstructing cancer phylogenies using Pairtree, a clone tree reconstruction algorithm | Ethan Kulman, Jeff Wintersinger, Quaid Morris | STAR Protocols 3(4):101706，2022 | DOI [10.1016/j.xpro.2022.101706](https://doi.org/10.1016/j.xpro.2022.101706)；PMID 36129821；PMC9494285 |

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` Part A（第 3–136 行） | 期刊版 PMC JATS XML 轉文字（章節、段落、圖說） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9780082&rettype=xml` |
| `fulltext.md` Part B（第 137 行起） | STAR Protocols PMC JATS XML 轉文字 | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9494285&rettype=xml` |

- 期刊版的 Supplementary Information（Pairs Tensor 數學、ISA 違反偵測、模擬細節）沒取得；bioRxiv 全文與 PDF 被網站擋下（回傳 HTML），沒讀預印本。
- `fulltext.md` 只留本機（`.gitignore` 已擋）。

## 程式與資料

- Pairtree：https://github.com/morrislab/pairtree
- 模擬器 Pearsim：https://github.com/morrislab/pearsim
- 實驗資料（模擬＋B-ALL）：https://github.com/morrislab/pairtree-experiments
