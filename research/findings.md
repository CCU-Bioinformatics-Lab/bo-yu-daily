# 研究問題現況（論文 ↔ 實驗）

每個研究問題一段：目前結論、文獻證據（`research/`）、實驗證據（`lab_report/`）、狀態。數字取自連到的 README，細節以那裡為準。新增實驗或調查時，在對應問題加一個連結；結論改變時改這裡。建立：2026-11-24。

## Q1 somatic SNV 在 HP1／HP2 各半嗎？

- **結論：** 扣掉 LOH 等流失片段後接近各半：COLO829 體染色體 9.24 比 9.31 個／Mb（比值 0.993），HG008 比值 0.97（CI 0.93–1.01）。chrX 例外（HG008 0.66，inactive X）。兩者都不知親源，各只有一株細胞株。〔實測〕
- **文獻：** [爸媽 SNV 假說與方案](literature/surveys/parental_snv_2026-11-07/summary.md)、[腫瘤演化歷史](literature/surveys/tumor_evolution_history_2026-11-05/summary.md)
- **實驗：** [COLO829 比例](../lab_report/hp_snv_ratio/2026-11-06_colo829_hap_snv_ratio/README.md)、[HG008 比例](../lab_report/hp_snv_ratio/2026-11-06_hg008_hap_snv_ratio/README.md)、[PRCGAP 8 株](../lab_report/hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio/README.md)、[PRCGAP 深度](../lab_report/hp_snv_ratio/2026-11-10_prcgap_snv_vs_hap_depth/README.md)、[COLO829 深度](../lab_report/hp_snv_ratio/2026-11-10_colo829_hp_depth_snv/README.md)
- **狀態：** 定案。diplosim 固定 50%（使用者 2026-11-12，第一階段 SNV-only）。

## Q2 相鄰 SNV 的 HP 彼此獨立嗎？

- **結論：** 相距 ≥ 1 kb 時沒有否定獨立（不等於證實）。1 kb 內局部偏向同一條 HP，這種配對約占 COLO829 SNV 的 2.5%、HG008 的 4.5%。〔實測〕
- **文獻：** [爸媽 SNV 假說與方案](literature/surveys/parental_snv_2026-11-07/summary.md)
- **實驗：** [SNV HP 獨立性](../lab_report/hp_snv_ratio/2026-11-07_snv_hp_independence/README.md)
- **狀態：** 定案。每個 SNV 獨立；1 kb 內的局部聚集暫不模擬。

## Q3 後代會在同一條 HP 上帶著祖先的 SNV 嗎？

- **結論：** HG008 支持。main clone SNV 在 8 株 clone 落在同一條 HP：全基因組 97.7%（3,158／3,232；隨機約 6.6%），copy number 1+1 區 98.0%。只有一個細胞株；59% 的 main clone SNV 定不出 HP。〔實測〕在腫瘤 long read 文獻中沒找到直接檢驗。〔論文〕
- **文獻：** [HP 真值樹的文獻根據](literature/surveys/hp_tree_evidence_2026-11-20/summary.md)
- **實驗：** [主幹 SNV 對的相對關係](../lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/README.md)、[1+1 區逐 SNV](../lab_report/hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance/README.md)、[全基因組逐 SNV](../lab_report/hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance/README.md)
- **狀態：** HG008 支持；其他腫瘤未查。

## Q4 diplosim 產生的資料和真實資料多接近？

- **結論：** 計數層大致落在真實範圍內，但模擬比真實乾淨：深度 VMR 模擬約 1，HG008 4.66、HCC1395 5.7；模擬 read 全部有 HP。資料相似不能證明樹或演化過程（N3）。〔實測〕領域裡沒有公認的模擬器標準。〔論文〕
- **文獻：** [模擬器驗證方案](literature/surveys/sim_validation_methods_2026-11-18/summary.md)、[模擬器假設的文獻根據](literature/surveys/sim_standards_2026-11-19/summary.md)、[truncal 比例來源](literature/surveys/truncal_fraction_2026-11-21/summary.md)
- **實驗：** [HG008 HP 與計數](../lab_report/sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic/README.md)、[純腫瘤 VAF](../lab_report/sim_vs_real/2026-11-19_pure_tumor_vaf/README.md)、[HCC1395 1+1 區](../lab_report/sim_vs_real/2026-11-21_hcc1395_vs_diplosim_1p1/README.md)、[HG008 參數輸入 diplosim](../lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/README.md)
- **狀態：** 進行中（11-18 待辦 1）。

## Q5 加 HP 能讓 haploclone 重建得更好嗎？（模擬）

- **結論：** 單純條件（3 群、1,000 SNV、60×、purity 1.0，20 棵樹）下，clone 數對的樹從 6／20 增加到 13／20。多找回的多是 CCF 偏高的子 clone；樹形判斷沒有比「全猜直線」好。CCF 差 < 0.1 的群，加不加 HP 都分不開。〔實測〕
- **文獻：** [PhyClone 原版分析](phyclone_research/summary.md)、[方法調查](literature/surveys/methods_survey/summary.md)
- **實驗：** [單純條件基準](../lab_report/haploclone_reconstruction/2026-11-20_pure_tumor_baseline/README.md)、[HP 對 base（5 群）](../lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base/README.md)、[一次改一個參數](../lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat/README.md)、[增益與 CCF](../lab_report/haploclone_reconstruction/2026-11-16_hp_gain_by_ccf/README.md)
- **狀態：** 進行中（11-18 待辦 2）；深度、純度分析等這項說清楚後再做。

## Q6 HG008 單細胞能獨立建出和 8 株一樣的樹嗎？

- **結論：** 8 株參考樹的 3 層巢狀分枝（111、48、16 顆細胞）有單細胞支持。但只用單細胞獨立建樹時，前兩版沒有完整重現這 3 層；排樹規則有問題，還不能當成兩棵樹不同的證據。〔實測〕
- **文獻：** [公開資料調查](literature/surveys/sc_longread_datasets_2026-10-26/summary.md)、[獨立證據盤點](literature/surveys/independent_evidence_2026-11-06/summary.md)
- **實驗：** [8 株建樹](../lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/README.md)、[單細胞檢查參考樹](../lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md)、[單細胞獨立建樹](../lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/README.md)
- **狀態：** 進行中（11-18 待辦 3）。

## Q7 同一條 read 的共現能幫忙分開 clone 嗎？

- **結論：** HG008 的 SNV 密度（每 Mb 約 5.3 個）下，加共現的上限和只看計數一樣；SNV 密度高很多時才明顯有幫助。模擬的共現偏樂觀。〔實測〕
- **文獻：** [long-read 建樹補搜](literature/surveys/longread_tree_search_2026-10-19/summary.md)、[B04 肺癌 long read 定相](literature/papers/B04_lung_longread_phasing_2022/summary.md)
- **實驗：** [HG008 SNV 對](../lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/README.md)、[共現上限](../lab_report/cooccurrence/2026-11-16_cooccurrence_oracle/README.md)、[3 群群層級](../lab_report/cooccurrence/2026-11-17_clone3_group_level/README.md)
- **狀態：** 暫停。diplosim 的共現程式 2026-11-18 暫時移除（`diplosim/DECISIONS.md`）。
