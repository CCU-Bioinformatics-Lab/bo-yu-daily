# M09 第一手資料

- 題名：Inferring the Mutational History of a Tumor Using Multi-state Perfect Phylogeny Mixtures
- 作者：Mohammed El-Kebir, Gryte Satas, Layla Oesper, Benjamin J. Raphael
- 期刊：Cell Systems 3(1):43–53，2016
- DOI：[10.1016/j.cels.2016.07.004](https://doi.org/10.1016/j.cels.2016.07.004)
- PMID：27467246（Europe PMC 沒有全文）

## 本機原始檔

| 檔案 | 內容 | 來源（2026-11-20 取得） |
|---|---|---|
| `arxiv_1604.02605v1.pdf` | arXiv 預印本 v1（2016-04-09），38 頁，含附錄 | https://arxiv.org/pdf/1604.02605 |
| `cellsystems_mmc1_supplement.pdf` | 正式版補充資料 | https://ars.els-cdn.com/content/image/1-s2.0-S2405471216302216-mmc1.pdf |
| `fulltext.md` | 上面兩份用 `pdftotext -layout` 轉出的文字；第 2226 行起是補充資料 | 本機轉檔 |

PDF 與 `fulltext.md` 只留本機，不進 repo。

## 沒有存的

- **正式版主文：** `cell.com` 與 `sciencedirect.com` 都回 HTTP 403。arXiv v1 和正式版的模擬設定不同（見 `summary.md`）。
- **正式版圖 3：** 沒有放進 repo（出版社的圖）。重新取得：
  `https://ars.els-cdn.com/content/image/1-s2.0-S2405471216302216-gr3_lrg.jpg`（3379 × 2424；A 分圖在上半部）。

## 官方與程式連結

- 專案頁：https://raphael-group.github.io/projects/spruce/
- 程式與模擬資料：https://github.com/raphael-group/spruce
  - `data/sims/n_5_noisy/`：300 組（`.data`、`.true`、`.edgelist`）
  - `data/sims/n_5_perfect/`：60 組
  - `data/sims/n_15_noisy/`：20 組
  - `data/sims/n_5_inf_alleles_violations/`：120 組
  - `result/`：只有 A22 的結果，沒有模擬的候選樹數量
