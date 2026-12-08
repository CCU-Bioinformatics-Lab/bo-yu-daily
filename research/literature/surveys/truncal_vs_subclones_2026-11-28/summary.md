# truncal 比例 vs subclone 數：文獻＋公開資料調查總結（2026-11-28）

**問題（使用者 2026-11-28）：** 「truncal 比例會影響 subclone 的數量，繼續往這方向去調查。」4 個 subagent 平行：線 1 多區域 cohort、線 2 泛癌單樣本與方法偏差、線 3 理論與單細胞、線 4 公開資料再分析。

## 結論

1. **相關非常穩定，因果不明。** 4 個資料集（PCAWG、TCGA Raynaud、TRACERx421、Liu 2020）都是 subclone 越多，truncal 比例越低（ρ 約 −0.55 到 −0.80）；控制深度／偵測力、突變量、purity、癌別、取樣區域數後仍在〔再分析〕。
2. **沒有論文直接量過這個關係。** 3 條文獻線讀了約 47 篇全文（34 篇建檔 T01–T52），都沒有直接比較「全部 SNV 的 truncal 比例 vs clone 數」。
3. **重建方法本身就能產生整個模式。** Liu 2020：同一個腫瘤只換 pipeline，clone 數和 clonal 比例 ρ = −0.80（277／277 個腫瘤各自為負），clonal 絕對數也跟著變少〔再分析〕。SMC-Het、MOBSTER、Tarabichi 2021 說明方法可往兩個方向偏〔論文〕。
4. **生物機制有模型與 driver 層級的支持。** sweep／瓶頸讓主幹長、clone 少（Niida 2020、Waclaw 2015 模型；Turajlic 2018 腎癌轉移 clonal 0.87 vs 原發 0.32；TRACERx421 clonal driver 數和 truncal 比例偏 ρ +0.44）〔論文〕〔再分析〕。
5. **算術效應：** 每個 subclone 都必須有自己的突變，clone 越多、subclonal 突變越多，比例自然下降。TRACERx421 裡 clonal 絕對數幾乎不變（ρ +0.13），比例下降主要來自這個效應〔再分析〕。
6. **樹形無關：** 控制 clone 數後，TRACERx branching_index 偏 ρ 0.06、TCGA tree score 偏 ρ 0.07〔再分析〕。

**可以說：** 「truncal 比例和 clone 數穩定負相關，多資料集、多種控制後仍在。」
**不能說：** 「truncal 比例影響 clone 數。」至少三個成因（生物 sweep、重建方法、算術定義）都能各自產生這個相關，現有觀測資料分不開。

## 各線紀錄

- 線 1：`lane1_multiregion.md`（T01–T11）
- 線 2：`lane2_pancancer_methods.md`（T20–T29）
- 線 3：`lane3_theory_sc.md`（T40–T52）
- 線 4：`lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/`、`2026-11-28_tcga_raynaud_truncal_vs_subclones/`、`2026-11-28_liu2020_truncal_vs_subclones/`；PCAWG：`2026-11-28_pcawg_truncal_vs_subclones/`

## 對 diplosim 的意義（給週會，不是決定）〔推論〕

- 現在 clone 數固定 3、比例獨立抽，不會出現這個相關；只有 clone 數也變動時才有意義。
- 候選：clone 數變動時，固定「每個 subclone 的突變數分布」，相關會自然出現（算術效應），不需要額外的連動參數。
- 要拆開成因，唯一乾淨的路是真值已知的模擬＋同一套重建（P3、Q3），這也是模擬驗證路線本身。

## 未做

- Jamal-Hanjani 2017、Espiritu 2018 拿不到全文；Watkins 2020、CONIPHER 2024、Kessler & Levine 沒讀。
- SMC-Het 真值與預測檔在 Synapse（要登入）沒取得。
- 各篇 Supplementary 與圖本身多半沒看。
