# M34 第一手資料

- 題名：Arborist: Prioritizing Bulk DNA Inferred Tumor Phylogenies via Low-pass Single-cell DNA Sequencing Data
- 作者：Leah L. Weber, Chih Yao Ching, Chuong Ly, Yuhong Pan, Yiyun Cheng, Chaoran Gao, Peter Van Loo（通訊作者，MD Anderson）
- 期刊：bioRxiv 預印本，2026-02-28 上線（v1，new results，CC BY-NC），未經同儕審查
- DOI：[10.64898/2026.02.26.707773](https://doi.org/10.64898/2026.02.26.707773)；Europe PMC：PPR1221954（只有摘要，沒有全文）；無 PMID／PMCID

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | **只讀摘要**＋程式 README。第 1–8 行是 bioRxiv 摘要；第 12 行起是 GitHub README（輸入輸出格式、參數），不是論文正文 | 摘要：`https://api.biorxiv.org/details/biorxiv/10.64898/2026.02.26.707773`；README：`https://raw.githubusercontent.com/VanLoo-lab/Arborist/main/README.md` |

- 沒拿到全文：bioRxiv 全文頁與 PDF 對自動下載回 403；Europe PMC 標 inEPMC=N。方法細節（變分推論的模型、模擬設定、MPNST 資料）都沒讀到。要補全文請使用者手動下載 PDF 放進本目錄（`.gitignore` 已擋 PDF）。
- `fulltext.md` 只留本機。

## 程式

- https://github.com/VanLoo-lab/Arborist（BSD-3-Clause；bioconda `arborist`；Python，依賴 numpy／scipy／pandas／numba／networkx／pygraphviz）
- 文件：https://VanLoo-lab.github.io/Arborist/
