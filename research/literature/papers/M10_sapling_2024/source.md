# M10 第一手資料

- 期刊版題名：Inferring and summarizing tumor phylogenies from bulk DNA data（Qi, Schmidt, El-Kebir；Algorithms for Molecular Biology 2026, 21:5；收稿 2025-02-19，接受 2025-12-27；open access）
- 會議版題名：Sapling: Inferring and Summarizing Tumor Phylogenies from Bulk Data Using Backbone Trees
- 會議版作者：Yuanyuan Qi, Mohammed El-Kebir
- 會議：WABI 2024，LIPIcs 312:7:1–7:19，2024-08-26
- DOI：[10.4230/LIPIcs.WABI.2024.7](https://doi.org/10.4230/LIPIcs.WABI.2024.7)
- 預印本：bioRxiv [10.1101/2024.04.10.588891](https://doi.org/10.1101/2024.04.10.588891) v1（2024-04-14，只有一版）
- 期刊版：[10.1186/s13015-025-00295-5](https://doi.org/10.1186/s13015-025-00295-5)。補充檔 Additional file 1 沒取得。

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-02 取得） |
|---|---|---|
| `wabi2024.pdf` | WABI 會議版，open access，含附錄 | https://drops.dagstuhl.de/storage/00lipics/lipics-vol312-wabi2024/LIPIcs.WABI.2024.7/LIPIcs.WABI.2024.7.pdf |
| `biorxiv_v1.pdf` | bioRxiv 預印本 v1 | https://www.biorxiv.org/content/10.1101/2024.04.10.588891v1.full.pdf |
| `amb2026.pdf` | 期刊版，20 頁 | 使用者 2026-12-02 下載 |
| `fulltext.md` | 三份用 `pdftotext -layout` 轉出的文字；PART 1 WABI、PART 2 bioRxiv、PART 3 期刊版（去縮排、去空行） | 本機轉檔 |

PDF 與 `fulltext.md` 只留本機，不進 repo。

## 程式

- 資料與結果：https://github.com/elkebir-group/Sapling-data

- https://github.com/elkebir-group/Sapling（BSD-3；Software Heritage 封存 swh:1:dir:5b1f3fb5f04eaee56b52b596583bd6826a815230）
- Bioconda：`conda install -c bioconda sapling`
- README 範例：`sapling --tau 5 --rho 0.9 -f example/example_input.tsv > example/example_output.tsv`；求解器預設 fastppm，也可用 cvxopt、gurobipy（2026-12-02 讀 README，〔未核對〕程式本身）
