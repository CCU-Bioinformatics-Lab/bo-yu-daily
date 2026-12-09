# M42 第一手資料

- 題名：Lineage-Based Subclonal Reconstruction of Cancer Samples
- 作者：Linda Katharina Sundermann（SubMARine 第一作者，見 M17）
- 類型：博士論文（Dr. rer. nat.），Universität Bielefeld, Faculty of Technology，2019 年 1 月
- 指導：Jens Stoye（Bielefeld）、Gunnar Rätsch（ETH Zurich）、Quaid Morris（University of Toronto）
- DOI：[10.4119/unibi/2935248](https://doi.org/10.4119/unibi/2935248)；URN：urn:nbn:de:0070-pub-29352486；授權 CC-BY 4.0
- 來源查法：OpenAlex 以題名搜得 → DataCite 取得摘要與授權 → Bielefeld PUB OAI-PMH 取得下載連結

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `PhDThesis_Sundermann.pdf` | 全文 PDF（2,692,530 bytes，與 DataCite 登記大小相同） | PUB 原站（`https://pub.uni-bielefeld.de/download/2935248/2935249/PhDThesis_Sundermann.pdf`）有防爬蟲驗證，改用 Internet Archive 存的同一網址 |
| `fulltext.md` | 上面 PDF 用 `pdftotext` 轉成文字（約 9,500 行；數式、圖會碎成多行） | 同上 |

- 只細讀：摘要、2.3 規則（sum rule）、3.5 決定 lineage 數、4.1／4.3 模糊性、5.1–5.2 實作與模擬、6.2–6.3 結果、第 7 章。MILP 細節（3.3）、第 5 章各效能實驗、附錄沒細讀。
- PDF 與 `fulltext.md` 只留本機。

## 程式

- Onctopus：https://github.com/ratschlab/onctopus（Python，MILP 用 CPLEX 12.6.1）
