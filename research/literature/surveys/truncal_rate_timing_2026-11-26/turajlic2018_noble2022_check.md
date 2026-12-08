# 核對：Turajlic 2018 與 Noble 2022 有沒有研究「truncal 比例 vs 樹形／clone 數」（2026-11-28）

**結論：兩篇都沒有用「全部 SNV 的 truncal 比例」。** 兩篇談的都是 **driver** 層級：
- Turajlic 2018：clonal driver 多的腫瘤，clone 少、ITH 低；subclonal driver 多的腫瘤，樹高度分支。這是「driver 的 truncal 程度 ↔ clone 數／分支」的相關，而且一部分是定義造成的（clone 和樹都用 driver 事件定義）。
- Noble 2022：空間結構決定演化模式；連續 selective sweep 產生近似直線的 driver 樹，腺體結構產生分支樹。模型有 passenger，但分析只用 driver 樹，沒有報 truncal SNV 比例。
- 所以「早期 sweep 同時讓 truncal 比例變高、樹變簡單」在兩篇裡**只有 driver 層級的支持**，SNV 層級仍是〔推論〕。

**讀法：** Europe PMC fullTextXML（Turajlic PMC5938372；Noble PMC8825284）轉純文字，逐段讀 Summary／Results／Discussion 相關段與 Methods 定義。全部〔論文全文〕。Supplementary、圖本身沒看。

## 1. Turajlic 2018 Cell（TRACERx Renal）

- 資料：101 位 ccRCC、1,206 個區域；主要是 driver panel 定序加部分 WES（short read）。
- clonality 門檻（panel）：「we call mutations with CCF>0.5 as clonal mutations, mutations with CCF≤0.5 and CCF>0.1 are subclonal」，而且要在所有區域都 clonal 才算腫瘤層級 clonal。
- ITH index 定義：「Driver ITH refers to the ITH index (# of subclonal variants/# of clonal variants) restricted to driver events」。**是 driver 事件的比值，不是全部 SNV。**
- 7 個演化亞型（規則式分類，用 unsupervised clustering 支持）：
  - 「multiple clonal drivers」（≥2 個 BAP1／PBRM1／SETD2／PTEN clonal 突變）：「These tumors harbored a smaller number of clones (mean = 5, range [1–14]) and had limited ITH (11 out of 12 cases had ITH < cohort wide median value)」；作者解讀：「fixation of multiple driver mutations and SCNAs causing a clonal sweep during tumorigenesis」。
  - 「PBRM1 → SETD2」：「highly branched trees (>10 clones per tumor; range [3–23]), the highest mean ITH score in the whole cohort」；和腫瘤大小無關（平均 105 mm vs multiple clonal driver 107 mm）。
  - 「VHL mono-driver」：「limited branching and a monoclonal structure」，多為早期（平均 45 mm）。
  - 37 例無法分型。
- 預後：ITH index 高在單變量和 PFS 相關（HR 2.4），校正後不顯著（p = 0.48）；「Low ITH, High wGII」進展最快。
- **限制：** clone 由 driver 事件定義（driver tree），所以「clonal driver 多 → subclonal driver 少 → driver clone 少」部分是同義反覆〔推論〕；沒有報全部 SNV 的 truncal 比例；ccRCC 單一癌別。

## 2. Noble 2022 Nat Ecol Evol（Spatial structure governs the mode of tumour evolution）

- 方法：2D agent-based 模型；每次分裂依 Poisson 加突變，「Most mutations are passenger mutations with no phenotypic effect. The remainder are drivers」；樹是 driver 樹：「The program records the immediate ancestor of each clone (defined in terms of driver mutations)」。
- 指標：D（clonal diversity，inverse Simpson）、n（每個細胞平均 driver 數＝樹深）、J¹（tree balance）。
- 四種模式：non-spatial → selective sweeps（83% 模擬落在此區）；invasive glandular → 中度分支，最符合實體腫瘤資料；gland fission → 高度分支；boundary growth → 近中性、星狀。
- 定義：「if a population undergoes a succession of non-overlapping clonal sweeps then at most two clones coexist at any time, and hence D ≤ 2」；sweep 區＝D < 10/3。
- 真實資料（ccRCC、NSCLC、乳癌、間皮瘤多區域；乳癌、葡萄膜黑色素瘤單細胞）：「The majority of data points (28 of 35) lie above a trajectory corresponding to sequential selective sweeps … and below a reference curve that represents an intermediate degree of branching」，即實體腫瘤多為「branching evolution with a small number of main branches」。
- 和 SNV 比例最接近的部分：Fig. 5 的累積突變數 vs 1/f；作者的結論是空間結構會改變 VAF 分布形狀，用它推論選擇會出錯。**沒有報 clonal／truncal 比例。**
- **限制：** 2D 模型；driver 樹；D 從定序資料推估會偏低。

## 3. 對 diplosim 與週會的意義〔推論〕

- 四篇（Dentro 2021、Frankell 2023、Turajlic 2018、Noble 2022）全文都沒有直接量「全部 SNV 的 truncal 比例 vs 樹形／clone 數」。
- 支持「連動」的只有 driver 層級：clonal driver 多、早期 sweep → clone 少、樹簡單（Turajlic 實測、Noble 模型）。要延伸到 SNV truncal 比例，需要假設「sweep 前累積的 passenger 跟著 driver 一起變 truncal」，這合理（hitchhiking：Noble Extended Data 圖說「Driver mutations are typically preceded by a string of hitchhiking passenger mutations with similar frequencies」）但沒有被直接量過。
- 第 9 節方案：A（維持獨立，TRACERx 模擬器也如此）仍是目前傾向；B（依演化模式連動）有 driver 層級的生物根據，但連動強度沒有數據可設參數。帶到週會。
