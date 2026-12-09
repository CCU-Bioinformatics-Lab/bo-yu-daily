# M16 fastppm（Schmidt, Qi, Raphael, El-Kebir；Bioinformatics 2025，ISMB）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。Supplementary（推導、PPLA、模擬方法、beta-binomial 實驗圖）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（90 棵樹測速度；40 棵 20× 樹測重建）；真實資料 POP66 CRC PDX 沒有真值，只比擬合。輸入：固定一棵 clonal tree＋各突變讀數（已做 CN 校正，f 估的是 descendant cell fraction）。單樣本：損失按樣本可分，文中直接以 m = 1 推導。程式公開（C++＋Python，MIT）。〔論文〕[L.12, L.38, L.44, L.102, L.114]
- 方法：解「固定樹下，找滿足樹約束的頻率使損失最小」（Perfect Phylogeny Regression, PPR）；用樹結構對偶動態規劃（TSDDP），支援任意可分凸損失。〔論文〕[L.10, L.43, L.46]

## 方法〔論文〕

- PPR：給樹 T 與讀數 V、D，找 F = UB（U ≥ 0、列和 ≤ 1）使損失 L(F | V, D) 最小 [L.43]。損失可逐樣本拆開，所以 m = 1 即一般情形 [L.44]。
- 群視為一個突變時，可合計讀數，或取平均 VAF＋平均深度以保留單一突變的變異度（TRACERx 做法）[L.39]。
- 複雜度：ℓ2 O(min{n², n·d̄·log r})；分段線性 O(nk log²(nk))；binomial／beta-binomial 用 ADMM（交替解 n 個一維問題與 ℓ2 PPR）或分段線性近似（PLA-k、PPLA）[L.20–35, L.78, L.82, L.86–99]。

## 結果〔論文〕

- ℓ2：平均比 projectppm 快 111.1 倍，比 Mosek 快 858.49 倍，解相同 [L.103]。
- binomial：ECOS／Mosek／Clarabel 大多失敗；fastppm-ADMM 比 CVXOPT 快 400.1 倍，損失最多高 4%；PPLA 與 CVXOPT 相當或略低 [L.105]。
- **過度離散資料上，beta-binomial 損失比 binomial 更接近真值頻率**（圖在補充資料）[L.106]。
- 換進既有工具：Sapling* 在 n = 50 快 406 倍，n = 500 也跑得完；CITUP* 快 5–10 倍；Orchard* 快 3–5 倍；改動都 < 50 行程式 [L.109–110]。
- 20× 低深度、n = 50、m = 50：F1 Orchard 0.84、Orchard* 0.82、Sapling*（binomial）0.90 [L.114–115]。
- POP66 下採樣到 20×：Sapling* 的頻率對原始資料 ℓ2 誤差 2.181，比 Orchard 2.448 低；binomial NLL 10720.6 vs 10793.5 [L.117–127]。

## 限制

- 作者：實作沒用到「拓撲小改時增量重算」；只做最大似然，沒對 f 積分求邊際似然 [L.132]。〔論文〕
- 作者：突變／樣本比大時問題高度不定，無法精確重建 [L.131]。〔論文〕
- 〔推論〕beta-binomial 的離散參數 ρ 是輸入還是可估，主文沒寫，需看程式。

## 對本研究的意義〔推論〕

- 問題 3：目前 ρ 是在「分群」階段估，樹結構沒參與；用 fastppm 在固定樹上解 beta-binomial PPR，可做 ρ 的 profile likelihood，把「群間頻率差」和「位點離散」分開估。
- 問題 4：單樣本下很多樹在 PPR 損失上幾乎同分；fastppm 夠快，可對全部候選樹算 binomial PPR 損失，把「損失與最佳差 < 卡方門檻」的樹定義成帶噪音的相容集合（比純 sum rule 判定更貼讀數）。
- 問題 1：低深度下 binomial 損失勝 ℓ2[L.115]，支持 haploclone 保留讀數似然而不是退回頻率距離。

## autoexp 可能方向

1. **固定樹的 ρ profile likelihood（問題 3）**
   - 做法：以 haploclone 的 MAP 樹為固定拓撲，ρ 取格點，每格用 fastppm beta-binomial PPR 求最小 NLL，取 NLL 最低的 ρ；和分群階段估的 ρ、外部給的 ρ 比較。
   - 需要：fastppm Python 綁定（確認 beta-binomial 離散參數介面）；HG008、HCC1395 的 hVAF 讀數與 haploclone 樹。
   - 第一步：在 diplosim 加已知 ρ 的過度離散讀數（若模擬器尚無雜訊模型，先在讀數層後處理），看 profile 能否回收 ρ。
2. **以讀數損失定義相容集合（問題 4）**
   - 做法：對每份資料列舉 5 群的全部候選樹，用 fastppm binomial PPR 算損失；以似然比門檻定相容集合，對照 12-08 的 sum-rule 相容集合。
   - 第一步：40 棵樹各算一次，記錄兩種相容集合大小與真樹是否在內。

## 相關

- [M15](../M15_fastbe_2024/summary.md) fastBE：同作者，ℓ1 特例。
- [M10](../M10_sapling_2024/summary.md) Sapling：主要受益者（Sapling*）。
- [M12](../M12_orchard_2024/summary.md) Orchard、[M13](../M13_pairtree_2022/summary.md) Pairtree：ℓ2 近似的代表。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：非唯一解（同 El-Kebir 組）。
