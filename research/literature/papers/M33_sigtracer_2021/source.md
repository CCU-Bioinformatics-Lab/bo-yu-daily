# M33 第一手資料

- 題名：Clone decomposition based on mutation signatures provides novel insights into mutational processes
- 作者：Taro Matsutani, Michiaki Hamada
- 期刊：NAR Genomics and Bioinformatics 3(4):lqab093，2021
- DOI：[10.1093/nargab/lqab093](https://doi.org/10.1093/nargab/lqab093)；PMID：34734181；PMC：PMC8559167

## 本機原始檔

| 檔案 | 內容 | 來源（2026-12-09 取得） |
|---|---|---|
| `fulltext.md` | PMC JATS XML 用腳本轉成文字（章節、段落、表格、圖說）。**很多行內公式在 XML 只有圖片或 TeX，轉檔後變空白**（例如 Eq. 1 的 beta-binomial 參數、生成過程迴圈內容） | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8559167&rettype=xml` |

- 已讀全文（公式細節缺）。沒有 PDF；Supplementary（Table S1–S10、Eq. S4–S12、Section S2 模擬細節）沒取得。`fulltext.md` 只留本機。

## 程式

- https://github.com/qkirikigaku/SigTracer（MIT；C++ 核心＋Python 腳本；最後更新 2021-12）
