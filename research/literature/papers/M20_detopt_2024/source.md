# M20 第一手資料

**只讀摘要＋程式 README／原始碼**：bioRxiv 全文在本環境無法自動下載（網站擋自動存取），沒讀到正文、圖、模擬數字。

- 題名：Determining Optimal Placement of Copy Number Aberration Impacted Single Nucleotide Variants in a Tumor Progression History
- 作者：Chih Hao Wu, Suraj Joshi, Welles Robinson, Paul F. Robbins, Russell Schwartz, S. Cenk Sahinalp, Salem Malikić（bioRxiv API 給的是縮寫：Wu CH, Joshi S, Robinson W, Robbins PF, Schwartz R, Sahinalp SC, Malikić S）
- 出處：bioRxiv 2024-03-13 v1（CC BY-NC-ND）；2026-12-09 查 bioRxiv API 與 Crossref，未登記期刊版
- DOI：[10.1101/2024.03.10.584318](https://doi.org/10.1101/2024.03.10.584318)；Europe PMC PPR819372；不在 PMC

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | 只有題名、作者、摘要 | `https://api.biorxiv.org/details/biorxiv/10.1101/2024.03.10.584318` |

- 方法細節改從 GitHub README 與 `src/detopt_placements.py` 讀（`gh api`，2026-12-09），summary 中標〔程式〕。

## 程式

- https://github.com/algo-cancer/DETOPT（Python ≥ 3.10，需 Gurobi 授權；repo 未標授權）
- https://github.com/Chih-Hao-Wu/DETOPT-P：repo 描述為 "extension to DETOPT, incorporating phased variants"（2023-12 建立）；2026-12-09 比對 `src/detopt_placements.py` 與 DETOPT 版本完全相同，沒找到 phase 相關程式碼。
