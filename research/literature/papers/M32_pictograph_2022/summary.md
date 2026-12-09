# M32 PICTograph（Zheng, Niknafs, Wood, Karchin, Scharpf；Bioinformatics 2022）

**只讀摘要＋出版社網頁的模型轉述（非逐字全文）。** 細節數字來自 `fulltext.md` L.13–28 的轉述筆記，可信度低於其他篇，引用前最好對原文。

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫（此篇指摘要或轉述筆記）；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。PICTograph 對「多棵樹一樣可能」的處理方式是 ensemble 呈現，對準本研究的相容集合問題。

## 一句話

- 真值來源：只有模擬（4,050 個模擬病人）；IPMN 17 例沒有真值。輸入：多區域 bulk 的 alt／total 讀數＋事先估好的 purity、CN、multiplicity。**只為多區域（2–6 份）設計與測試，單樣本沒提**。程式公開（R）。〔論文〕[L.9、L.21、L.26、L.28]

## 方法〔論文〕

- 似然：binomial；VAF = m × CCF × p ÷ (c × p + 2(1 − p))，m、c、p 視為已知常數。[L.15]
- 分群：先依「在幾份樣本被偵測到」把突變分組，各組獨立分群，每組用 **BIC 在 K = 1–15 選群數**，病人群數＝各組相加。[L.18]
- 先驗：分派 Dirichlet(1,…,1)；CCF 為 Beta(1,1) 搭配 Bernoulli 指示 η（ϑ ~ Beta(5,2)）。[L.16–17]
- 推論：JAGS MCMC（20,000 抽、thin 10、burn-in 1,000）。[L.19]
- 建樹：取 MAP；CCF ≥ 0.01 算存在；lineage precedence 容忍 0.1、sum condition 容忍 **0.2**；Gabow–Myers 列舉；同分的樹以 **ensemble** 呈現共同邊。[L.20]
- 推論模型沒有 beta-binomial／過度離散項；Beta 雜訊只用在模擬資料。[L.28]

## 結果〔論文〕

- 模擬：K ∈ {5, 7, 10}、purity 0.5–0.9、100–300×、2／4／6 區域，每群突變數 ~ Poisson(10)，全在二倍體區。[L.21]
- 100×、4 區域時頂樹祖先關係正確率：PICTograph 80.9%（IQR 56.3–97.7%）、Canopy 74.1%、SCHISM 73.6%、LICHeE 40.6%。[L.23]
- 群數：**群數誤差最低的是 Canopy**，PhyloWGS 一致低估群數；正文沒有群數誤差的數字。[L.24]
- CCF：PICTograph 的 IQR 比對手窄 2–3 倍。[L.25]
- IPMN：IP22 83 突變 → 10 群、6 棵等機率樹；IP29 → 6 群、2 棵；IP09 155 突變 → 12 群、4 棵。[L.26]

## 限制

- 〔論文〕purity／CN／multiplicity 的誤差沒有傳到後驗；sum condition 依賴無限位點；MAP 建樹忽略 CCF 不確定性。[L.27]
- 〔推論〕「依偵測樣本數分組」在單樣本時完全失效（全部同一組），其分群就退化成普通 BIC 混合模型。
- 〔推論〕每群約 10 個突變、K=5–10，比我們每群上百個 SNV 少；群數表現本身也不是最好。

## 對本研究的意義〔推論〕

- **問題 4（相容集合大）**：真實資料上作者也得到 2–6 棵等機率樹 [L.26]，處理方式不是硬挑一棵，而是畫 ensemble、標出所有樹共有的邊。這給了我們報告方式的先例：單樣本的相容集合可報「共有邊」與「共有邊中真值邊比例」，而不是只報 exact tree。
- **問題 2（subclonal CN 多切）**：容忍 0.2 的 sum condition [L.20] 是一個軟約束作法；CN 誤差造成 CCF 偏移時，硬 sum rule 會把樹排除、軟約束不會。〔推論〕但這屬於調門檻，若要用，容忍值要事先定好一次、不跟著結果反覆調。
- **問題 1 / 3**：BIC 選群、binomial 無過度離散，沒有可借的新東西；反而是「BIC 群數也不是最好」的又一例。

## autoexp 可能方向

1. **（問題 4）相容集合共有邊報告。** 做法：對 40 棵樹，把 haploclone 的 sum-rule 相容集合取交集（所有樹都有的父子邊）與邊頻率，報告「共有邊數」與「共有邊中真值邊比例」，作為 exact tree 以外的群層級指標。需要：現有相容集合輸出，純後處理。便宜第一步：10 棵樹先算，看共有邊是否幾乎都對。
2. **（問題 4 × HP）共現能否打破 ensemble 平手。** 做法：在方向 1 的非共有邊上，檢查 `--pair-pool` 的共現證據是否偏向真值那一邊。便宜第一步：只看相容集合 = 2 棵的案例。

## 相關

- [M31](../M31_pastri_2017/summary.md) PASTRI、[M09](../M09_spruce_2016/summary.md) SPRUCE：同樣用 Gabow–Myers 列舉 sum rule 相容樹。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：同樣輸入 CN、multiplicity；PhyClone 會傳遞不確定性，PICTograph 不會。
- [M29](../M29_pyclone_vi_2020/summary.md) PyClone-VI：PICTograph 的比較對象之一（PyClone）。
