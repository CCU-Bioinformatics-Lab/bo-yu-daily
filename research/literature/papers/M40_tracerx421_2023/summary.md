# M40 TRACERx421 肺癌演化（Frankell et al.；Nature 2023）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析；〔再分析〕＝用本機 Zenodo 表格自己算。`[L.N]` 指本機 `fulltext.md` 行號（PMC 段落一段一行，行很長）。Supplementary Note（CONIPHER 基準測試）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。這篇是 CONIPHER（M39）與 TRACERx 模擬框架（diplosim 的來源）的伴隨論文。使用者 2026-12-09 已允許用 short read 資料（如 TRACERx）當驗證參考。

## 一句話

- 真值來源：無真值；401 棵樹是 CONIPHER 在多區域 WES 上的重建 [L.15]。方法驗證用自建模擬框架 150 組 [L.105–107、L.173]。輸入：421 位 NSCLC 病人、1,644 個區域、WES 中位深度 413× [L.11]。**多區域**（建樹要 ≥ 2 個區域有可用 CN）[L.15]。處理後資料與模擬程式公開（Zenodo 7822002；本機有副本）。〔論文〕

## 方法重點〔論文〕

- **CONIPHER 分群：** 依各區域有無突變先分組，再各組跑 PyClone；≥ 50 個突變的組最多 10 群，< 50 個則最多「突變數 ÷ 5」群，避免小組多切；平均 95.4% 突變進入建樹 [L.98]。建樹時再刪假群，平均刪 2% 突變（中位 0%）[L.99]。也列舉替代樹 [L.100]。
- **truncal 定義：** 能包住所有其他群的群 [L.102]。
- **模擬框架（diplosim 的來源）：**
  - clone 數 n 依樣本數分組均勻抽：8–16（2–3 個樣本）、12–24（4–7）、22–30（> 7）；說是 TRACERx421 與既有研究觀察到的範圍 [L.109]。
  - 樹形：先建 n 葉的完整二元樹，再隨機刪葉到 n 個節點；理由是任何樹都能展開成二元樹 [L.109]。
  - 每條邊的 SNV 數、truncal／subclonal 比例、SCNA 都從 TRACERx421 經驗分布抽 [L.111]；SNV 一律放在 x 那條 allele [L.112]；邊上事件隨機排序 [L.113]。
  - 每個樣本含 3–8 個 clone，比例 Dirichlet(1) [L.115]；讀數 Poisson 深度＋Binomial alt；雜訊 SNV 用隨機 clone 比例算 VAF [L.117–118]。
  - 篩選條件：purity > 20%、SNV > 150、**truncal 比例 < 90%** [L.106]。

## 結果〔論文〕

- 401 個腫瘤建得出樹；平均每腫瘤 4.2 個 truncal、2.8 個 subclonal driver [L.15]。
- 77% 至少一次 WGD；19% 有 subclonal WGD；10% 有平行的多次 subclonal WGD [L.16]。
- subclonal expansion 造成「看似 clonal」的多為祖先型（89%）；26% 腫瘤有末端（recent）expansion [L.34]。recent expansion 大者 DFS 較差（HR 1.70）[L.41]。
- SCNA ITH 高 → DFS 較差（HR 1.38）；突變 ITH 與 DFS 無關 [L.37]。
- 作者強調單一區域會系統性低估 ITH [L.44]。
- 〔再分析〕本機 `20221110_TRACERx421_evolutionary_metrics.tsv`：subclone 數中位 8（IQR 5–13，範圍 0–42，n = 401）；subclonal 突變比例中位 0.31（IQR 0.15–0.51）。既有 lab_report：subclone 數與 truncal 比例 ρ −0.57（`lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/`）。

## 限制

- 〔推論〕樹是多區域重建結果，不是真值；CONIPHER 偏好線性樹（M39 [L.206]）、刪 < 5 突變的群，都會影響樹深度與 clone 數。
- 〔推論〕模擬的 n = 8–30 遠多於 diplosim 固定的 3／5 clone；「樹形來自二元樹剪葉」沒有和真實樹比較過。
- 〔推論〕「truncal < 90%」篩選會讓模擬的 truncal 比例分布被截斷。

## 對本研究的意義〔推論〕

- **問題 5（TRACERx 5 clone 樹比 diplosim 淺）：** diplosim 照這套框架建樹（二元樹剪葉）[L.109]。本機 Zenodo 同時有 401 棵真實樹與作者自己用同一框架產生的 500 個模擬腫瘤與樹（`20221109_TRACERx421_simulated_trees.table.tsv`，Parent/Child 邊表）。先比「作者模擬 vs 真實」就能分辨：淺的差距是**框架本身**造成，還是 **diplosim 移植**造成。
- 可能原因之一：真實樹經 CONIPHER 刪小群、併群後才得出；模擬真值沒經過這一步。若作者模擬也比真實深，差距可能來自重建端而非生物。
- **問題 5（subclone SNV 分配不均）：** 本機指標表有 `median_muts_per_subclone`、`subclone_mutation_evenness`，可直接當參考分布。
- **問題 1：** 本機有逐區域突變表（`20221123_TRACERx421_mutation_table_region.fst`），可估「真實腫瘤單一區域內，兩群 CCF 差 < 0.05 有多常見」，給 5 clone 少切一個現實基準。

## autoexp 可能方向

1. **分辨樹太深來自框架還是移植（問題 5）**
   - 做法：用同一個深度定義（根到葉最長邊數 ÷ clone 數），比三組：TRACERx 真實 401 棵、作者 500 個模擬、diplosim 40 棵。在相同 clone 數下比較（作者模擬 n ≥ 8，所以先比 8–15 個 clone；5 clone 用剪葉到 5 的 diplosim 對照）。
   - 需要：本機 Zenodo 副本（真實樹是 `.rds`，要 R 讀）；diplosim 真值樹。
   - 第一步：只讀模擬邊表 `simulated_trees.table.tsv`，算每個模擬腫瘤的深度，對照 `evolutionary_metrics` 的真實 `num_subclones`／`branching_index`。作者模擬也比真實深 → 原因在框架或重建端，diplosim 移植沒錯。
2. **subclone SNV 數均勻度對照（問題 5）**
   - 做法：在 diplosim 樹上照 TRACERx 定義算 `subclone_mutation_evenness`，和 401 個腫瘤的分布比。
   - 第一步：先確認這欄的定義（Supplementary 或 figurecode 的 R 程式），再算 diplosim 40 棵。
3. **真實腫瘤單一區域裡「CCF 相近的群」有多少（問題 1）**
   - 做法：逐區域取每群平均 PhyloCCF，算同一區域內兩群 CCF 差 < 0.05 的比例，以及這些群是否靠其他區域才分得開。
   - 第一步：讀 `mutation_table_region.fst`，只算比例。比例很高 → 5 clone 少切在單樣本下是常態，評估時應改用「可分辨的 clone 數」。

## 相關

- [M39](../M39_conipher_2024/summary.md) CONIPHER：本篇用的分群與建樹方法。
- [M27](../M27_alpaca_2025/summary.md) ALPACA：同一 cohort 的 clone CN。
- [T01](../T01_hessey_tracerx_met_2026/summary.md) TRACERx 轉移（伴隨論文）；[T61](../T61_liao_nsclc_evolutionary_subtypes_2020/summary.md) TRACERx100 樹形亞型；[T81](../T81_qi_ppm_nonuniqueness_2019/summary.md) 多解。
- [T24](../T24_tarabichi_practical_guide_2021/summary.md)：單樣本低估 subclone 數。
- [truncal 比例 vs subclone 數](../../surveys/truncal_vs_subclones_2026-11-28/summary.md)、[truncal 比例 vs 樹形](../../surveys/truncal_vs_treeshape_2026-11-30/summary.md)。
