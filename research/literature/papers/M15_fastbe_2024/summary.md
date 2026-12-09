# M15 fastBE（Schmidt, Raphael；PLoS Comput Biol 2024）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。S1 Text（證明、模擬參數、搜尋細節）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（隨機樹＋usage，40× 讀數）；真實資料（14 例 B-ALL、2 個 CRC PDX）沒有真值，只比 sum condition 違反量與頻率誤差。輸入：多樣本突變層級讀數（只用 CN 中性區 SNV），**不需先分群**。單樣本：模型允許（「one or more」），但評估全是 ≥ 5 份樣本。程式公開（`raphael-group/fastBE`）。〔論文〕[L.19, L.23, L.118–119, L.129]
- 方法：把建樹拆成「固定樹的 ℓ1 迴歸」＋「樹空間搜尋」；固定樹的 ℓ1 迴歸有 O(mnd) 動態規劃解，再仿 Orchard 一次加一個突變。〔論文〕[L.9, L.55, L.104–105]

## 方法〔論文〕

- ℓ1-VAFRP：固定 clonal 矩陣 B，找 usage U 使 ‖F − UB‖₁ 最小；對偶問題化為樹上頂點標記問題，用分段線性凹函數做樹上 DP，O(mnd)（d＝樹深）[L.55, L.73, L.77, L.83]。
- 推論：ℓ1 誤差 ≥ sum condition 總違反量；誤差為 0 若且唯若每個節點都滿足 sum condition [L.79–80]。
- SPR 或加一個節點後可增量重算 [L.57–58]；比 Gurobi 快 95.6 倍、比 CPLEX 快 105.1 倍，warm start 再快 6.2 倍 [L.115–116]。
- 搜尋：固定突變順序，每次把新突變接到最佳父節點並可「收養」父節點的部分子節點 [L.105]。
- **依樹分群（p-PCMC）**：在突變樹上切 k−1 條邊，每群必須是樹上連通子圖，最小化群內 ℓp 距離；用遞迴二分法，每次二分可在 O(mn²) 精確解 [L.110–112]。群數 k 要使用者給（B-ALL 用手動肘部法）[L.132]。

## 結果〔論文〕

- 模擬 n = 3–10 群、m = 5–25 樣本：fastBE、Pairtree、Orchard 的成對關係 F1 幾乎相同（n = 10：0.965／0.972／0.965）[L.119]。
- n = 50：F1 fastBE 0.825、Orchard 0.805、Pairtree 0.749；n = 1000、m ≥ 50：fastBE 平均 1229.8 秒，Orchard 71749.1 秒 [L.122–123]。
- 樣本數／群數比接近 1 時，正確率急升（sharp transition）；m ≥ 50 且 n < 100 時 F1 中位 0.987 [L.124]。
- 依樹分群（20× 模擬）：ARI、NMI 都高於 Orchard 的樹上分群與 PyClone-VI；PyClone-VI 最差 [L.126–127]。
- B-ALL：三方法樹都不同；fastBE 頻率誤差平均 1.2×10⁻³（Pairtree 2.1、Orchard 1.7）；Pairtree／Orchard 的樹較深（平均深度中位 15.3／17.04 vs 10.2），常排成長鏈 [L.130–133]。

## 限制

- 作者：只處理 CN 中性區 SNV；建議改用 CCF 或 descendant cell fraction 處理 CN；不允許突變丟失 [L.141]。〔論文〕
- 作者：長鏈中很多突變可任意重排而不影響擬合，直接比對樹很難 [L.130]。〔論文〕
- 〔推論〕ℓ1 迴歸不是讀數似然，深度 40× 時比 binomial 粗（M16 的低深度實驗支持此點）。
- 〔推論〕單樣本 m = 1 時，樣本／群數比 = 1/5，遠在 sharp transition 之下；只靠頻率的突變樹會趨向一條按頻率排序的鏈。

## 對本研究的意義〔推論〕

- 問題 1：依樹分群「群必須是突變樹上的連通塊」——若突變樹的分支由 read 共現決定，兩個 CCF 相近（差 < 0.05）但分屬兩支的兄弟 clone 會因不連通而自然分開，這是純 VAF 分群做不到的。
- 問題 4：Corollary 2 給出「ℓ1 誤差＝0 ⇔ 滿足 sum condition」，可當作相容集合的快速判定與排序（違反量最小者優先）。
- 問題 5：作者觀察 Pairtree／Orchard 傾向推出長鏈深樹；評估模擬器樹深時要注意「推論方法本身偏深」這個偏差。

## autoexp 可能方向

1. **共現定分支、再依樹分群（問題 1）**
   - 做法：先用 hVAF＋pair-pool 共現建 SNV 層級（或細群層級）的樹，再用 fastBE 的連通塊二分法切 k 群；群數仍用現有 bootstrap LRT 或 GIC。
   - 需要：haploclone 每對 SNV 的共現計數；fastBE 的 p-PCMC 程式或自寫二分。
   - 第一步：在 34 棵群數 ≠ 5 的樹中，取被併掉的那對真 clone，統計兩群 SNV 之間「有 read 同時覆蓋」的配對數與 11 的比例；若兄弟 clone 間 11 ≈ 0、親子間 11 > 0，方向可行。
2. **sum condition 違反量當相容集合篩選器（問題 4）**
   - 做法：對 5 群所有候選樹（5 群有 1296 棵有根標記樹）〔推論〕，用 ℓ1 誤差（＝違反量下界）快速算分，保留誤差在讀數噪音範圍內的樹當相容集合。
   - 第一步：真值群頻率加 40× binomial 噪音，算 40 棵樹的相容集合大小，和現行計分比較。

## 相關

- [M16](../M16_fastppm_2025/summary.md) fastppm：同作者，把 ℓ1 推廣到 binomial／beta-binomial。
- [M12](../M12_orchard_2024/summary.md) Orchard：搜尋法來源，也有樹上分群。
- [M13](../M13_pairtree_2022/summary.md) Pairtree、[M14](../M14_calder_2019/summary.md) CALDER：比較對象。
- [M10](../M10_sapling_2024/summary.md) Sapling：同領域，期刊版說 fastBE 真值距離接近。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：非唯一解。
