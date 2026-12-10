# autoexp 20261210

使用者授權（2026-12-10 14:05）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-11 13:00**。

## 目標
- **diplosim 更接近真實腫瘤，跨癌種、不過擬合單一資料集**（使用者 12-10）：
  - (T) 演化樹：clone 數、主幹比例、樹形（直線／分支／星狀）、CCF 間距、subclone SNV 分配，和多個真實樹資料集比。
  - (B) bulk long read 定序資料：hVAF 分布、位點雜訊 ρ、HP ref leak、深度離散、1 kb cis HP、讀數共現，和 6 株 long read 腫瘤＋正常比。
- haploclone **只拿來跑小資料驗證，不改重建程式**；看到的重建問題寫進 REVIEW 專節「給重建軟體的改進建議」。
- 評估單位：
  - (T) 一個真實樹資料集（必要時再分癌種）：TRACERx 421（肺，多區域）、TRACERx Renal（腎，多區域）、PCAWG（38 癌種，單樣本 WGS）、TCGA Raynaud 2018（19 癌種，單樣本 WES）、Morita 2020／Miles 2020（AML 等，單細胞 panel）、Williams 2022 MPN、Kamizela 2025 CML（單細胞 colony WGS 樹）。
  - (B) 一株細胞株：HG008（胰）、HCC1395、HCC1937、HCC1954（乳）、H1437、H2009（肺）。

## 已知背景（開場讀知識庫；每條附來源路徑）
- 已知結論：
  - N＝3 時真實資料的直線樹比例遠低於 diplosim：TCGA 11%（122／1,125）、TRACERx 28%（5／18），diplosim 66%；可能部分來自重建（單樣本只在 CCF 和 > 1 時能判分支）（`lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/README.md`）。**要重新檢驗**，這是 (T) 的主要候選瓶頸。
  - 主幹比例：PCAWG 中位數 0.689（各癌種 0.43–0.94），TRACERx 0.69；CONIPHER 預設 0.5 沒根據，批次流程從 TRACERx 抽（`lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/`、`research/literature/surveys/truncal_fraction_2026-11-21/summary.md`）。**沿用**當輸入分布，按癌種抽。
  - 主幹比例和 subclone 數負相關（PCAWG、TCGA、TRACERx 去掉定義效應後仍在）；絕對 clone 數取決於取樣與方法，排名較穩（`lab_report/sim_vs_real/2026-12-06_five_datasets_method_check/`）。**沿用**：比較用相對量與分層，不硬對絕對 clone 數。
  - TRACERx 5 clone 樹偏淺，把 CCF 差 < 0.1 或 SNV < 5 的親子 clone 併起來後 TVD 0.154（p 0.14）（`autoexp/20261209/REVIEW.md`）。**沿用**這個觀測模型，並在其他資料集上重驗。
  - bulk：`--hp-ref-leak 0.027 --hp-rho 0.020` 讓 HG008 主幹 hVAF 對上（KS 0.021），只用一株（`autoexp/20261209/REVIEW.md`）。**要重新檢驗**：其他 5 株用同一組值是否也對。
  - germline ρ（正常樣本、不篩 AF）：HCC1395 0.007–0.008、HG008 0.010–0.012（同上）。
  - diplosim 已確認不用改：CCF 間距（TRACERx α＝1）、主幹 CCF＝1、6／7 clone 樹形（`autoexp/20261208b/REVIEW.md`）。**要在多資料集重驗**。
  - 差距 < ~0.1 不細調（記憶：simulator-not-overfit）。
- 文獻裡現成的方法：
  - 模擬器驗證多只驗重建能力；逼真度靠輸入參數取自真實資料；定量比較前例在演化模擬文獻（`research/literature/surveys/sim_tree_bulk_validation_2026-12-07/summary.md`）。
  - Tree score（Raynaud 2018）＝1 − 葉節點平均深度 ÷（N − 1）（`research/literature/papers/T20_raynaud_pancancer_ith_2018/`）。
- 資料位置：`research/literature/surveys/multi_cancer_longread_data_2026-12-10/summary.md`；樹資料都在 `/big8_disk/boyu114/benchmark_data/`（TRACERx、TRACERx_Renal_Turajlic2018、PCAWG、TCGA_Raynaud2018、Morita2020、Miles2020、Williams2022、Kamizela2025）。
  - long read：`/big8_disk/Google_somatic_data/bams/<株>/`（ONT 腫瘤＋正常 CRAM，沒有 HP tag）；真值 SNV `/big8_disk/Google_somatic_data/benchmarking/orthogonal-tools-benchmark/vcfs/`（H1437 85k、H2009 162k、HCC1395 123k、HCC1937 55k、HCC1954 24k）；phased germline `/big8_disk/Somatic_calling/<株>/ClairS/v0.4.0-ssrs/tmp/clair3_output/phased_output/`；CN：CASTLE Wakhan `/big8_disk/boyu114/benchmark_data/CASTLE/`。HG008 沿用上一輪。

## 三條線（並行；外圈可以調整或寫理由推翻）
- 主線 (T) 演化樹逼真度：
  1. 先建基線：同一套統計量（clone 數分布、主幹比例、每個 N 的樹形 r、CCF 最近間距、subclone SNV 份額）算在每個真實資料集與 diplosim（輸入照各資料集的 N 與主幹比例抽）。
  2. 每個真實資料集各套它自己的觀測模型（單樣本／多區域／單細胞），讓模擬樹經過同樣的「看得到什麼」再比，避免把重建造成的差異當成生成器的錯。
  3. 打最大差距（候選：N＝3 直線比例、TRACERx 深度、subclone SNV 份額）。
- 第二線 (B) bulk 資料逼真度：
  1. 6 株各算 HP 讀數（用 phased germline 對真值 SNV 做逐位點 haplotag，不寫新 BAM）、量 germline ρ、主幹 hVAF、ref leak、1 kb cis HP、共現密度、深度離散。
  2. diplosim 用各株自己的深度、CN、SNV 數模擬，比分布；雜訊參數只在調參株擬合，在保留株檢驗。
- 探索線：單樣本 bulk（PCAWG、TCGA）、多區域（TRACERx）、單細胞（AML、MPN、CML）三類真實樹，N 相同時樹形差多少？用 diplosim 真值樹＋三種觀測模型，看能不能重現三類之間的差異（能 → 差異來自觀測；不能 → 生成器缺機制）。haploclone 跑小資料當單樣本觀測模型。
- 上一輪「大膽但沒做」的處理：
  - 片段層級 HP 深度比 → 第二線（細胞株有 Wakhan 片段，可以量）。
  - 漏讀比例 ε 依位點變動 → 第二線候選（6 株量到 ε 的分散度後再決定）。
  - 帶 HP tag 的 germline 讀數量 ε → 第二線（逐位點 haplotag 就能做）。
  - TRACERx 多區域偵測模型 → 主線第 2 步。
  - HG008 單細胞替 bulk 候選樹排序 → 不做：屬於重建，這輪不改重建；記進「給重建軟體的改進建議」。
- 使用者給的方向：主線轉向模擬器逼真度，樹與 bulk 都要；跨癌種、不過擬合單一資料集（例如 TRACERx）；haploclone 只跑小資料驗證、不改重建；一定要記錄重建可改進的地方（12-10）。
- 新機制試探：每 3 小時至少 1 個。

## 資源
- 同時程序上限：40（112 核、多人共用，開場負載約 31）。
- 計算量：diplosim 一棵 < 0.1 秒；樹統計秒級；逐位點 haplotag 每株約 2.5 萬～16 萬位點，pysam 依染色體平行，估每株 < 1 小時（第一株實測後更新）；haploclone 預先分群每棵約 8 秒。記憶體不是限制（503 GB，可用 330 GB）。
- 磁碟上限（新產物總量）：50 GB（/bip8_disk 剩 1.7 TB）；資料放 `/bip8_disk/boyu114/autoexp_20261210_data/`；中間檔每個嘗試結束就刪（使用者 12-10 授權）。

## 規則
### 這次放寬的階段性限制
- 無（12-08、12-09 已放寬：short read 可當參考、diplosim 可模擬雜訊、參數不固定）。

### 硬限制（不放寬）
- **不改重建程式**：haploclone 與預先分群的原始碼不動，只用現有 binary 跑小資料。
- 不 push、不合併；main_work commit 只在 branch `autoexp/20261210`；diplosim 改動開新 branch（從 main 開，`site-overdispersion` 的雜訊選項可以 merge 進研究 branch 使用），新功能預設關、預設輸出逐位元不變、`cargo test` 全過。
- 拷貝數輸入維持整數（使用者 12-09）。
- 不 commit 論文全文、PDF、金鑰、個人資料；輸入資料唯讀；不重新下載實驗室已有的大型資料。
- 不動 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool` 的未 commit 修改。
- 中間檔放 `run_*/<子目錄>/`、`verify_*/<子目錄>/`，嘗試結束即刪；只留摘要表、圖、分數。
- 執行中的 job 用凍結的 binary 副本（`autoexp_20261210_data/bin/`）。

## 回溯
- 起點：tag `autoexp-start-20261210`；這段期間的 commit 都在 branch `autoexp/20261210`，主線不動。
