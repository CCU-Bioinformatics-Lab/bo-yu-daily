# bulk 建樹方法論文最常拿來比較的工具（2026-12-02）

**問題（使用者 2026-12-02）：** 調查 bulk 重建演化樹的方法論文中，最常被拿來當比較對象的重建軟體。

**做法：** 只算「論文實際跑過、放進評估」的對手，不算只在文獻回顧提到的。11 篇方法論文，每篇對每個對手算 1 次。來源標記：〔全文〕＝本機或 PMC 全文讀到；〔網頁〕＝web-fetch 讀出版社網頁，部分是模型摘要；〔未核對〕＝只有摘要沒有原文句子。

## 結論

1. **PhyloWGS 最常被比：11 篇裡 7 篇。** 從 2015 到 2025 年都在，是事實上的基準方法。
2. **Pairtree 第二：5 篇。** 2022 年後的新方法（Orchard、fastBE、PhyClone、Sapling、MyClone）幾乎都比它。
3. **近兩年的新方法互相比：** Orchard（3 篇）、fastBE（2）、CONIPHER（2）。PhyClone 2025 比了 PhyloWGS、Pairtree、CONIPHER、fastBE、Orchard，涵蓋目前主流。
4. **CITUP、LICHeE、CALDER 各 2–3 篇**，多出現在 2019–2022 的論文。
5. **只做分群的 PyClone／PyClone-VI** 常被當分群步驟的對照（3 篇），不是建樹對手。
6. 〔推論〕若要替 haploclone 挑比較對象，PhyloWGS＋Pairtree 是審稿人最可能要求的基本組；要和 2024–2025 的新方法比，再加 Orchard、fastBE 或 CONIPHER。

## 統計表

| 被比較的工具 | 次數 | 哪些論文拿它比較 |
|---|---:|---|
| PhyloWGS | 7 | SPRUCE 2016、Pairtree 2022、PICTograph 2022、CALDER 2019、SMC-Het 2024、PhyClone 2025、MyClone 2025 |
| Pairtree | 5 | Orchard 2024、fastBE 2024、PhyClone 2025、Sapling（WABI 2024）、MyClone 2025 |
| Orchard | 3 | fastBE 2024、PhyClone 2025、Sapling（WABI 與期刊版） |
| PyClone／PyClone-VI（分群） | 3 | PhyloWGS 2015、PICTograph 2022（分群步驟）、MyClone 2025 |
| CITUP | 2–3 | Pairtree 2022、CALDER 2019、fastBE 2024〔未核對〕 |
| CALDER | 2–3 | Orchard 2024、MyClone 2025、fastBE 2024〔未核對〕 |
| LICHeE | 2 | Pairtree 2022、PICTograph 2022 |
| CONIPHER | 2 | PhyClone 2025、MyClone 2025 |
| fastBE | 2 | PhyClone 2025、Sapling（期刊版 2026） |
| 其他（各 1） | 1 | PASTRI、Canopy、SCHISM（Pairtree／PICTograph）；DPClust（SMC-Het 參考方法）；DeCiFer、Sclust、FastClone、SciClone、cfdna-wgs、CSR（MyClone）；PhyloSub、THetA、cloneHD（PhyloWGS）；MCT（Sapling 總結比較） |

## 每篇論文的對手與證據

| 論文 | 實際比較的對手 | 證據 |
|---|---|---|
| PhyloWGS（Genome Biol 2015） | PyClone、PhyloSub、THetA、cloneHD | 〔全文〕PMC4359439：「we compared the scores from PhyloWGS with those from PyClone」 |
| SPRUCE（Cell Syst 2016） | PhyloWGS | 〔全文〕本機 M09：補充 B.2 用預設參數跑 PhyloWGS |
| CALDER（Cell Syst 2019） | PhyloWGS、CITUP | 〔全文〕PMC7263382：「CALDER outperforms PhyloWGS and CITUP in the estimation of mutation frequencies」 |
| Pairtree（Blood Cancer Discov 2022；讀 bioRxiv v1） | PASTRI、CITUP、LICHeE、PhyloWGS | 〔網頁〕「compare Pairtree, a stochastic search method, against three exhaustive enumeration methods」 |
| PICTograph（Bioinformatics 2022） | SCHISM、Canopy、PhyloWGS、LICHeE；分群步驟用 PyClone、sciClone | 〔網頁〕「Canopy was run under settings that do not incorporate copy number alterations」 |
| Orchard（PLoS CB 2024） | Pairtree、CALDER | 〔網頁〕「We benchmark Orchard's reconstructions against Pairtree and CALDER」 |
| fastBE（PLoS CB 2024） | Pairtree、Orchard；另 CALDER、CITUP〔未核對〕 | 〔網頁〕部分為模型摘要 |
| SMC-Het（Nat Biotechnol 2024） | 參考方法 DPClust、PhyloWGS（另有 31 份參賽方法） | 〔全文〕本機 M07 |
| Sapling（WABI 2024／AMB 2026） | WABI：Pairtree、Orchard、MCT；期刊：Orchard、fastBE、MCT | 〔全文〕本機 M10 |
| PhyClone（Bioinformatics 2025） | PhyloWGS、Pairtree、CONIPHER、fastBE、Orchard | 〔全文〕本機 M01：「PhyClone, Pairtree, CONIPHER, Orchard, and fastBE are all capable of utilizing pre-clustering」 |
| MyClone（BMC Bioinf 2025） | PyClone-VI、SciClone、PhyloWGS、cfdna-wgs、FastClone、Pairtree、CONIPHER、DeCiFer、Sclust、CALDER、CSR | 〔全文〕本機 M11 [L.235] |

## 限制

- 樣本只有 11 篇，偏向 Raphael／El-Kebir／Morris 實驗室的方法論文；不是系統性回顧。
- 沒讀到：CONIPHER（Nat Protoc 2024，bioRxiv 回 403、PMC 沒收）、Canopy（PNAS 2016）、CITUP（Bioinformatics 2015）、LICHeE 的完整比較段落（PMC4501097 只找到它和 CITUP、單細胞的對照句）。這幾篇自己比了誰沒算進表。
- SubMARine（PMC7845980）只和 TRACERx 原文的樹比，沒跑其他工具，不計。
- 次數只反映「被當對手」，不代表準確度排名。
