# 學習網站「從 VAF 量突變速度」章節：逐項核對原文（2026-11-10）

圖在 `../tumor_evolution_history_2026-11-05/site/ch_g.py`（章節 id `vafrate`）。原文由 PubMed Central 全文取得：Williams 2016（PMC4934603，[10.1038/ng.3489](https://doi.org/10.1038/ng.3489)），Tarabichi 2018（PMC6548558，[10.1038/s41588-018-0258-x](https://doi.org/10.1038/s41588-018-0258-x)）。PMC 文字抽取時，數學式被去掉了，所以式子的形式依據的是 Tarabichi 的轉述和 Williams 的文字說明。

| 圖 | 元素 | 原文（節錄） | 位置 |
|---|---|---|---|
| 1 | 突變比例出生後不變 | "if a new mutation arises in a tumor of 100 cells, it will comprise a fraction of 1/100 ... after one generation has elapsed, we will have 2 cells with that particular mutation, but a total of 200 tumor cells, again a fraction of 1/100" | Williams, Model derivation |
| 2–3 | 數量對 1/f 是直線 | "the number of mutations detected should accumulate linearly with the inverse of their frequency"；Tarabichi："a linear relationship between the number of mutations M(f) present in a fraction f of cells and the reciprocal of that fraction" | Williams, Model derivation；Tarabichi 第 2 段 |
| 3 | 斜率 = 每次有效分裂的突變率 | "the coefficient is the mutation rate per effective cell division, and corresponds to the easily measureable slope" | Williams, Model derivation |
| 2–3 | 2、4、8、16 個細胞，2、6、14、30 個突變 | 教學數字，不是原文的數字 | — |
| 4 | 窗 0.12–0.24 | "For all samples we used a boundary of [0.12-0.24]" | Williams, Methods |
| 4 | > 0.25 當 clonal | "mutations with high allelic frequency (>0.25) are likely to be public (clonal)" | Williams, Results（CRC） |
| 4 | 左邊測不準 | "the limit for the reliable detectability ... is in the order of 10%" | Williams, Methods |
| 4 | purity ≥ 70%；窗內 ≥ 12 個 | "tumor purity ≥70% and a minimum of 12 reliably called private mutations within the fit boundary" | Williams, Methods |
| 4 | 深度 ≥ 10、≥ 3 條 read | "depth of coverage was ≥10 and at least 3 reads supported the variant" | Williams, Methods |
| 4 | R² ≥ 0.98 | "this stringent threshold of R² ≥0.98 was chosen to prevent over-calling neutrality" | Williams, Results |
| 4 | 只用二倍體區重做 | "performing the analysis using only mutations in diploid regions and found highly similar proportions" | Williams, Results |
| 5 | β 與 100 倍 | "if only 1 in 100 cell divisions leads to two surviving offspring (β=0.01), then the mutation rate μ is 100 times lower than the effective rate reported" | Williams, Results（mutation rate） |
| 5 | 兩棵樹的 μ、β 數字 | 教學數字 | — |
| 6 | 323／904、14 種癌 | 摘要："fits with high precision 323 of 904 cancers from 14 types" | Williams, Abstract |
| 6 | CIN 31／82、MSI 3／19 | "CIN cancers evolved neutrally (31/82, 37.8%) with respect to MSI cancers (3/19, 15.7%)" | Williams, Results |
| 6 | 胃癌 60／78 | "neutral evolution in 60/78 (76.9%) cases" | Williams, Results |
| 6 | MSI 速率 > 15 倍 CIN | "more than 15-fold higher in the MSI group" | Williams, Results |
| 6 | C>T 近 10 倍 | "C>T mutations occurred at ... a rate nearly 10-fold higher than any other type" | Williams, Results |
| 6 | 估計誤差 15% 以內 | "accurately recover (to within 15%) the mutation rate for 95% of simulations" | Williams, Methods（模擬） |
| 6 | 不符合直線就估不出 | "mutation rates of non-neutral cases (R²<0.98) cannot be estimated" | Williams, Results |
| 7 | WGD 37%、峰 ≤ 0.25 | "in tumors with whole genome duplications, i.e. 37% of tumors in the analyzed dataset, the peak of clonal mutations acquired after the whole genome doubling event is at or below VAF = 0.25" | Tarabichi 第一點 |
| 8 | 約 11% | "true rejection of neutrality in ~11% of simulations" | Tarabichi 第二點 |
| 8 | 53.5%、AUC 0.42、1,919 + 1,919 | "53.5% false positive neutral calls in non-neutral tumors ... area under the ROC curve of 0.42 for the classification of 1,919 neutral and 1,919 non-neutral tumors" | Tarabichi 第三點 |
| 8 | dN/dS | "dN/dS ratio analysis revealed significant positive selection in subclonal mutations of tumors classified as neutral" | Tarabichi 第四點 |
| 9 | 同步分裂、速率固定 | "synchronous cell divisions, constant cell death and constant mutation and division rates" | Tarabichi 第三點 |
| 9 | 後續的貝氏方法 | "A new paper by the same group introduces a Bayesian test"，本站沒有讀那篇 | Tarabichi 結語 |

示意圖的形狀不是資料，包括直方圖、細胞團和小直線圖。圖 6 的長條長度只表示倍數，「15 倍」原文是「超過」，「10 倍」原文是「接近」。
