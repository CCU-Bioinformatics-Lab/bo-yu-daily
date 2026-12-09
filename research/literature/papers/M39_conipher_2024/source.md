# M39 第一手資料

- 題名：CONIPHER: a computational framework for scalable phylogenetic reconstruction with error correction
- 作者：Kristiana Grigoriadis, Ariana Huebner, Abigail Bunkum, Emma Colliver, Alexander M. Frankell, Mark S. Hill, Kerstin Thol, Nicolai J. Birkbak, Charles Swanton, Simone Zaccaria, Nicholas McGranahan
- 期刊：Nature Protocols 19(1):159–183，2024（線上 2023-11-28）
- DOI：[10.1038/s41596-023-00913-9](https://doi.org/10.1038/s41596-023-00913-9)；PMID：38017136；不在 PMC（期刊版付費）
- 預印本：Research Square Protocol Exchange，DOI [10.21203/rs.3.pex-2158/v1](https://doi.org/10.21203/rs.3.pex-2158/v1)（2023-02-27，CC-BY 4.0）；Europe PMC PPR621749

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `CONIPHER_preprint_pex-2158v1.pdf` | **預印本** PDF，43 頁 | Research Square 原站已轉到 protocols.io、Europe PMC 的 PDF 連結過期；改用 Internet Archive 存的 `https://www.researchsquare.com/article/pex-2158/v1.pdf` |
| `fulltext.md` | 上面 PDF 用 `pdftotext` 轉成文字 | 同上 |

- **讀的是預印本，不是期刊版。** 期刊版正文付費；nature.com 只看得到摘要與 Key points，沒存。兩版內容可能有差。
- 沒讀 Supplementary Methods（統計檢定細節、SCE、edge probability 公式）。
- PDF 與 `fulltext.md` 只留本機（.gitignore 已擋）。

## 程式

- CONIPHER 建樹 R 套件：https://github.com/McGranahanLab/CONIPHER
- 分群＋建樹 wrapper：https://github.com/McGranahanLab/CONIPHER-wrapper
- 模擬框架：https://github.com/zaccaria-lab/TRACERx_simulation_tool（本機 submodule：`research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/`；diplosim 照它移植，見 `diplosim/docs/conipher_steps.md`）
