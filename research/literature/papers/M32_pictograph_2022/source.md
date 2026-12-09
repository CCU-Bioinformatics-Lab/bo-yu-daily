# M32 第一手資料

**只讀摘要＋出版社網頁的模型轉述，沒有逐字全文。**

- 題名：Estimation of cancer cell fractions and clone trees from multi-region sequencing of tumors
- 作者：Lily Zheng, Noushin Niknafs, Laura D. Wood, Rachel Karchin, Robert B. Scharpf
- 期刊：Bioinformatics 38(15):3677–3683，2022
- DOI：[10.1093/bioinformatics/btac367](https://doi.org/10.1093/bioinformatics/btac367)；PMID：35642899；PMC：PMC9344857
- 預印本：bioRxiv [10.1101/2021.06.12.448194](https://doi.org/10.1101/2021.06.12.448194)（2021-06-13，v1，作者 Zheng, Wood, Karchin, Scharpf；授權 cc_no）

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` L.1–12 | 摘要（PMC JATS XML 轉文字，逐字） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9344857&rettype=xml`（PMC 只有摘要，沒有 body） |
| `fulltext.md` L.13–28 | WebFetch 讀 OUP 文章網頁後由模型轉述的英文筆記（**非逐字**，引號內短句才是原文） | `https://academic.oup.com/bioinformatics/article/38/15/3677/6599018` |

- 拿不到全文的原因：PMC 版本未放全文；bioRxiv PDF／JATS 與 OUP PDF 對 curl 回 HTTP 403（Cloudflare 擋）；Europe PMC 預印本無全文（inEPMC=N）。WebFetch 可讀 OUP HTML 但拒絕逐字轉錄。
- 沒有 PDF；補充資料沒取得。

## 程式

- https://github.com/KarchinLab/pictograph（R，GitHub 未標授權，最後更新 2025-10）
