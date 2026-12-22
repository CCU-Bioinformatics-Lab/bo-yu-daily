# tools 索引

分析與繪圖腳本。整理日期：2026-11-04。每支腳本開頭的 docstring 有完整用法；本檔只說「哪支做什麼、先用哪支」。

從 repo 根目錄執行（`python3 -I tools/<腳本>`）。新寫腳本時，先查本檔有沒有能用的，再新增；新增後在對應的表加一列。

## 共用核心（先用這些）

以下腳本被多個實驗或其他腳本使用。改它們會影響很多結果，改之前先跑一次舊的實驗對照。

| 腳本 | 做什麼 | 被誰用 |
|---|---|---|
| `diplosim_ppc_hcc1395.py` | diplosim 和真實 HCC1395 的比較主程式：`real`（真實端 pileup）、`sim`（跑 diplosim）、`compare`（統計量與圖） | 19 個實驗、7 支腳本 |
| `diplosim_purity_holdout_v2.sh` | 一個 purity 跑完整比較流程：`NAME PURITY COVERAGE REAL_DIR` | purity holdout 系列 |
| `plot_diplosim_ppc_hcc1395.py` | PPC 的圖：每個統計量一格，模擬分布對真實值 | PPC 系列 |
| `ppc_distance_score.py` | 用距離（相對差距、z）評分 PPC，取代「在不在區間內」 | holdout、投影片 |
| `diplosim_ppc_mask_real.py` | 只重算真實端，可排除指定區域（例：抗體基因區），模擬端沿用 | `2026-11-03_diplosim_mask_ig_loci` |
| `diplosim_estimate_knobs.py` | 不跑模擬，直接從真實資料估 diplosim 旋鈕 | 11-01 系列 |
| `hcc1395_hp_split_prepare.sh` → `hcc1395_hp_split.py` | 真實 HCC1395 的 phasing、haplotag，再量 somatic SNV 的 HP 訊號 | PPC 真實端 |
| `seqc2_hcc1395_purity.py` | 用 SEQC2 真值量 HCC1395 subsample 的實測 purity | 5 支腳本 |
| `check_slides.py` | 檢查投影片是否符合 `report/report_rule.md` 的規則 | 每次做投影片 |

## diplosim 驗證主流程

> **2026-11-04 起暫停**（`diplosim/DECISIONS.md`）。以下只供重現既有結果，不要用來開新的 HCC1395 實驗。2026-11-06 起 `diplosim` 已移除 HP0、`prop_tagged`、`tag_concentration`、`mistag_rate`、`mistag_concentration`、`base_error`、`fract_noise`、`n_noise_clones`、`depth_dispersion`；要重現，先切回移除前的 commit。

1. **真實端（每個 subsample 一次）：** `bash tools/diplosim_purity_holdout_one.sh ...`：haplotag、ClairS HC 位點、pileup。
2. **模擬＋比較：** 設定 `OUT_ROOT`、`DIPLOSIM_PPC_RANGES=tools/diplosim_knob_ranges_hcc1395.tsv`、`KNOBS`，再跑 `bash tools/diplosim_purity_holdout_v2.sh <purity> <purity 範圍> <coverage> <真實端目錄>`。
3. **評分與畫圖：** `ppc_distance_score.py`、`plot_purity_holdout_trend.py`。
4. **只改真實端：** `diplosim_ppc_mask_real.py`。

完整指令照抄最新一次實驗：`lab_report/hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_diplosim_detection_curve/README.md` 第 3 節（`KNOBS` 見 `2026-11-01_diplosim_matched_normal`）。t50 的真實端表在 `lab_report/hcc1395/2026-10-31_hcc1395_ppc_tuning/2026-10-31_diplosim_ppc_hcc1395_lost045/tables/`。

## 資料檔

| 檔案 | 內容 | 來源 |
|---|---|---|
| `diplosim_knob_ranges_hcc1395.tsv` | diplosim 旋鈕的抽樣範圍（flag、lo、hi、lin／log） | `lab_report/hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_diplosim_knob_ranges` |
| `clairs_detection_curve_hcc1395.tsv` | ClairS 在 HCC1395 的偵測曲線 P(called \| alt reads) | `lab_report/hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_clairs_detection_curve` |

## 依主題

### diplosim 驗證（單次分析與圖）

| 腳本 | 做什麼 |
|---|---|
| `diplosim_purity_holdout_one.sh` | 一個 subsample 的真實端處理 |
| `cn_state_ascat_vs_diplosim.py` | CN 狀態分布：ASCAT（真實）對 diplosim |
| `split_alt_by_alt_count.py` | 「alt 分在兩條 HP」依 alt 數分組 |
| `plot_purity_holdout_trend.py` | purity 對統計量：真實值對模擬 95% 區間 |
| `plot_diplosim_purity_summary.py` | 10-31 至 11-01 holdout 的總結圖 |
| `plot_clairs_detection_curve.py` | ClairS 偵測曲線圖 |
| `plot_mask_ig_loh.py` | 抗體基因區遮罩前後的 LOH 比例 |
| `plot_vmr_repeat_cause.py` | t50 depth VMR 偏高的原因圖 |
| `plot_depth_vmr_explainer.py` | 解釋 depth VMR 與 φ（「預設」那一格的輸入已刪，畫不出來） |
| `plot_diplosim_demo.py` | 同一 seed 三種參數的示範圖 |
| `plot_diplosim_truth_tree.py` | 畫一次 diplosim 輸出的真值樹：每條邊新增幾個 SNV、各在 HP1／HP2 幾個，每個 clone 的比例與 CCF（`python3 tools/plot_diplosim_truth_tree.py <diplosim 輸出目錄> <out.png>`；範例 `diplosim/docs/figs/truth_tree_seed7.png`） |
| `diplosim_to_haploclone.py` | 把一次 diplosim 輸出轉成 haploclone 輸入（`data.tsv`、A1 用的 `data_hp.tsv`），真值另存 `truth.tsv`、`truth_tree.tsv`（`lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_first_run/`）（共現輸出 11-18 暫時移除） |
| `check_diplosim_input.py` | 把 haploclone 實際讀到的欄位（read 數、purity、拷貝數、分段、假 SNV 的拷貝數、read pair）和 diplosim 輸出逐欄核對，給 autoexp `gate input` 用；弄壞的輸入用 `diplosim_to_haploclone.py --legacy-cn` 產生 |
| `eval_diplosim_haploclone.py` | haploclone MAP 結果對 diplosim 真值：clone 數、ARI、pair accuracy、CCF 誤差（同上） |
| `run_diplosim_haploclone_batch.py` | 批次：多棵 diplosim 樹 × haploclone base／A1 × 多個 seed，平行執行；預設固定 3 群、1000 個 SNV、深度 40、purity 1.0（使用者 11-18；深度 11-22 由 60 改 40，之前的實驗是 60），`--coverage`、`--purity` 可改；輸出 `results.tsv`（`lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base/`、`2026-11-14_diplosim_haploclone_ofat/`）；`--modes` 只剩 `base`、`a1`（共現模式 11-18 暫時移除，見 `diplosim/DECISIONS.md`） |
| `summarize_diplosim_haploclone_batch.py` | 上一支的成對統計：每棵樹 A1 − base、t 95% CI、seed 間差異 |
| `draw_error_knobs.py`、`draw_tag_knobs.py` | 11-04 投影片的錯誤旋鈕、tag 旋鈕示意圖（不是資料） |
| `draw_diplosim_purity_holdout_plan.py` | holdout 計畫示意圖 |

### 真實資料量測

| 腳本 | 做什麼 |
|---|---|
| `measure_snv_base_error.py` | normal 樣本在 somatic SNV 位點的鹼基錯誤率（預設輸出路徑指向已刪目錄，執行時請指定輸出） |
| `normal_allelic_dispersion.py` | normal 樣本 germline het 的 allele 計數分散度 |
| `seqc2_hcc1395_clonality.py` | SEQC2 真值 VAF＋ASCAT CN 估 truncal SNV 比例 |
| `seqc2_snv_neighbors.py` | somatic SNV 的鄰居數：SEQC2 真值、均勻分布、模擬資料 |
| `caller_detection_calibration.py` | ONT somatic caller 對 SEQC2 真值的靈敏度 |
| `ascat_hcc1395_5khz/run_ascat.sh`（→ `run_ascat.R`） | HCC1395 ONT 5kHz 的 ASCAT |

### HG008

HG008 的 bulk 資料用共用副本 `/big8_disk/yungjen114/data/HG008/`（`docs/tumor_sample.md`「HG008」）。下列腳本多數需要 8 株 clone 或單細胞資料，共用副本沒有，目前跑不了。

| 腳本 | 做什麼 |
|---|---|
| `hg008_truth_tree_stats.py` | HG008 CN／SNV 統計（寫死的 `benchmark_data/GIAB/HG008` 已不存在） |
| `hg008_clone_tree.py` → `hg008_clone_events.py` → `hg008_bulk_hp.py` | clone 樹分析步驟 1–3 |
| `hg008_clone_hp_orient.py` | 每個 clone 樹 SNV 的 assembly haplotype |
| `hg008_phase_inheritance.py` → `plot_hg008_phase_inheritance.py` | 主幹 SNV 配對的同條／不同條關係在 8 株 clone 間是否一致（`lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/`）；畫圖那支要用一般模式跑（需要 matplotlib） |
| `hg008_snv_hap_inheritance.py` → `plot_hg008_snv_hap_inheritance.py` | HG008 1+1 區：每個 main clone／分支 SNV 在 8 株 clone 各落在 hap1 還是 hap2（錨點定方向）是否一致，加 119 顆單細胞的繼承檢查（`lab_report/hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance/`）；CNV 參數給 `all` 時改跑全基因組（`lab_report/hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance/`）；畫圖那支用一般模式跑 |
| `plot_hg008_hp_label_origin.py` | 11-25 Q1 圖：HP 原始編號 vs 轉成 GIAB 組裝座標後的一致率（55.3％／97.7％／隨機 6.6％），附轉座標示意（`lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin/`） |
| `diplosim_hg008_like_pick.py` | 從 diplosim 多個 seed 的真值樹中，挑直線且 subclone CCF 最接近 HG008（0.93／0.40／0.13）的一棵，輸出每段樹枝 SNV 數與 HP1／HP2（`lab_report/sim_vs_real/2026-11-24_diplosim_hg008_like/`） |
| `diplosim_tree_shape_census.py` | 用同一組 diplosim 參數重跑一段 seed，只讀真值樹分類樹形（直線／main clone 下分兩支／下一層才分兩支），輸出讀完即刪（`lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/select/shapes_10000.tsv`） |
| `hg008_example_pair_hap.py` | 一對主幹 SNV 在 8 株 clone 各落在 hap1 還是 hap2（用同區塊其他主幹 SNV 的 GIAB 標籤定方向）；`report/simple_truth_tree/gen.py` 讀它的輸出 |
| `hg008_sc_tree_check.py` | 用 119 顆 PTA 單細胞檢查 clone 樹 |
| `draw_hg008_clone_tree.py` | 畫 clone 樹與事件 |
| `download_hg008_clones_sc.py` | 下載 8 株 clone 分析結果和 119 個單細胞 VCF，可續傳，連線太慢會換新連線 |
| `hg008_tree_rebuild.py` | 用 QUAL 和拷貝數過濾後的 SNV，找出最大相容分枝組合，附 bootstrap |
| `hg008_vs_diplosim.py` | 比較 HG008 樹和 8 葉的 `diplosim` 樹的樹形與枝長 |
| `hg008_sc_clade_test.py` | 用 119 顆單細胞檢查重建樹的分枝和巢狀關係 |
| `plot_hg008_sc_clades.py` | 上一支的圖：細胞 × 分枝熱圖 |
| `hg008_sc_extract_calls.py` → `hg008_sc_candidate_matrix.py` → `hg008_sc_normal_filter.py` | 只用單細胞找候選 somatic SNV：抽 call、留 3–116 顆細胞且無 gnomAD 的位置、用 normal PacBio BAM 去 germline（`lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/`） |
| `hg008_sc_tree_build.py` | 上一步的位置建細胞樹：Jaccard + UPGMA + bootstrap，列出支持的分枝和專屬位置 |
| `hg008_sc_tree_compare.py` | 單細胞樹和 8 株參考樹雙向比對（尚未跑） |
| `hg008_full_tree_composition.py` | 8 株參考樹的 SNV 組成（不限 1+1）：exact 與 dollo 兩種放法，算 truncal 占全部與主線的比例 |
| `hg008_phyclone_input.py` | HG008 p23 bulk caller VCF → PhyClone 輸入 TSV（去 germline、NIST CNV 填 major/minor、purity 1.0），丟掉的 SNV 記原因 |
| `hg008_signature_batch.py` | HG008 8 株：96 context 計數（truncal／分支／private）、各株 private 與批次、bulk 對 8 株表的比對；參數＝輸出資料夾 |
| `hg008_signature_fit.R` | 用 MutationalPatterns（COSMIC v3.2）擬合上面的 spectra.tsv；在輸出資料夾內執行 |
| `plot_hg008_sc_independent_tree.py` | 單細胞獨立建樹第一輪的樹圖，畫法照 11-18 週報的參考樹頁（`lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/sc_tree.png`） |
| `hg008_sc_site_groups.py` | 方案 A 小檢查：找出現在同一組細胞的位置群，附打亂對照（README §7–8） |
| `hg008_sc_group_tree.py` → `plot_hg008_sc_group_tree.py` | 把方案 A 的位置群排成樹（合併、巢狀／互斥／衝突），再畫成 11-18 週報樣式的樹圖（README §11–12；加 site_matrix.npz 用第二版規則，§14–15） |
| `plot_hg008_sc_vs_ref_tree.py` | 11-18 週報的 8 株參考樹（ref-check 原圖）和單細胞樹並排比較（`sc_vs_ref_tree.png`；加 `v2` 畫排樹規則第二版 `sc_vs_ref_tree_v2.png`） |
| `hg008_sc_branch_inspect.py` | 查單細胞樹某一枝的位置：染色體、細胞內 VAF、normal 深度、bulk 腫瘤 alt、8 株有沒有 call（README §13） |
| `plot_hg008_tree_method.py` | HG008 參考樹產生流程的圖示（9 步，`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/how_tree_was_built.png`） |
| `plot_hg008_tree_ordering.py` | 上一張第 ⑤ 步的詳圖：用「一刀一刀切」說明怎麼排樹（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/how_tree_is_ordered.png`） |
| `plot_hg008_tree_stability.py` | 第 ⑥ 步的詳圖：bootstrap 重抽 1,000 次與 5 種門檻重跑（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/how_tree_stability_was_checked.png`） |
| `plot_hg008_sc_check_explainer.py` | 第 ⑦⑧ 步的詳圖：一顆細胞怎麼判定帶不帶、119 顆細胞熱圖、巢狀檢查（`lab_report/hg008_tree/2026-11-07_hg008_sc_check/how_the_tree_was_checked.png`） |
| `plot_hg008_sc_simple.py` | 簡單版：119 顆單細胞各落在哪一群 clone，附三個是非題（`lab_report/hg008_tree/2026-11-07_hg008_sc_check/which_clone_each_cell.png`） |
| `plot_hg008_sc_matching.py` | 簡單版：單細胞 VCF 怎麼對到選殖株的 SNV、怎麼整個分支一起判（`lab_report/hg008_tree/2026-11-07_hg008_sc_check/how_a_cell_is_matched.png`） |
| `plot_hg008_clones_explainer.py` | 基本知識圖：HG008 的 8 株選殖株是什麼（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/what_are_the_8_clones.png`） |
| `plot_hg008_singlecell_explainer.py` | 基本知識圖：119 顆單細胞怎麼定序、比 8 株選殖株多了什麼（`lab_report/hg008_tree/2026-11-07_hg008_sc_check/how_single_cells_were_sequenced.png`） |

### 樹重建（PhyClone 的 Python 版擴充；已移植到 haploclone）

`phyclone_hp.py`（A1／A2 emission）與 `phyclone_pairs.py`（C4 read 共現）是 Python 參考實作，Rust 版在 haploclone（`rust/docs/PORTING.md`）。新的實驗用 haploclone。

| 腳本 | 做什麼 |
|---|---|
| `phyclone_hp.py`、`phyclone_pairs.py`、`test_phyclone_pairs.py` | A1／A2、C4 的 Python 實作與測試 |
| `eval_hp_truth_phyclone.py` | MAP 結果對設計真值樹評分（被 5 支腳本使用） |
| `hp_truth_tree_to_phyclone.py`、`draw_hp_truth_tree.py`、`typical_truth_tree.py` | 設計真值樹：轉成輸入、畫圖、典型樹 |
| `summarize_hp_truth_topologies.py`、`summarize_random_tree_methods.py`、`eval_random_tree_phyclone.py` | 真值樹與隨機樹實驗的彙總 |
| `c4_pair_evidence.py`、`c4_pair_weight_diagnostics.py`、`c4_posthoc.py`、`c4_truth_vs_map.py`、`summarize_c4_robustness.py`、`summarize_truth_vs_map.py` | C4 診斷（輸入的模擬資料已在 11-04 刪除） |
| `eval_phyclone_dataset.py`、`test_eval_phyclone_dataset.py` | 論文 benchmark 的評估程式（haploclone V4） |

### 模擬器選擇（CONIPHER、Pairtree）

| 腳本 | 做什麼 |
|---|---|
| `conipher_sim_rerun.py` → `conipher_sim_check.py` | 重跑 CONIPHER benchmark 並核對 |
| `conipher_wgd_multiplicity.py` | CONIPHER clonal WGD 下的 truncal multiplicity |
| `pairtree_sim_check.py`、`pairtree_sim_to_phyclone.py` | 重跑 Pairtree 模擬並轉格式 |

### 其他

| 腳本 | 做什麼 |
|---|---|
| `draw_claude_md_workflow.py` | 把 `CLAUDE.md` 的工作流程畫成泳道圖 |
| `remote_zip_extract.py` | 用 HTTP Range 只解壓遠端 zip 的部分檔案 |

## 文獻調查

| 腳本 | 做什麼 | 被誰用 |
|---|---|---|
| `lit_fetch_paper.py` | 依 DOI 抓 PMC 全文或 PubMed 摘要，核對 DOI 後存成文字檔（NCBI 不穩時會失敗） | `research/literature/surveys/tumor_evolution_history_2026-11-05/` |
| `lit_check_quotes.py` | 檢查引文表的每段引文是否逐字出現在抓下來的文字 | 同上 |
| `colo829_hap_snv_ratio.py` | COLO829 公開 VCF：兩條單倍型的 SNV 數、密度（另出只算體染色體的版本）、同源配對比較 | `lab_report/hp_snv_ratio/2026-11-06_colo829_hap_snv_ratio/` |
| `plot_colo829_hap_snv_ratio.py` | 上一支的圖 | 同上 |
| `colo829_hp_depth_snv.py` | COLO829 T2T VCF：每條 HP 的深度（SNV 位點 DP）和該 HP 每 Mb 的 SNV 數，依 CN 片段與同源對比較 | `lab_report/hp_snv_ratio/2026-11-10_colo829_hp_depth_snv/` |
| `plot_colo829_hp_depth_snv.py` | 上一支的圖 | 同上 |
| `plot_colo829_t2t_overview.py` | 畫 COLO829 T2T（Sohn 2026）資料長什麼樣子：14 對同源 contig 上每個 SNV 的位置，加一筆 VCF 紀錄的解說 | `lab_report/hp_snv_ratio/2026-11-06_colo829_hap_snv_ratio/t2t_overview.png` |
| `draw_colo829_hap_explainer.py` | 上一個實驗的白話圖解（真實突變位置），輸出 HTML | 同上 |
| `colo829_event_evidence.py` | COLO829 不靠 SNV 數的證據：覆蓋度抽樣、ONT 雜合位點、同 read 定相 | `lab_report/hp_snv_ratio/2026-11-06_colo829_loss_events/` |
| `colo829_junction_reads.py` | 找連接 chr1 和 chr10 的 read，看它帶哪條等位基因 | 同上 |
| `colo829_event_summary.py` | 上兩支的彙總表與圖 | 同上 |
| `colo829_major_minor_timing.py` | 2:1 區把 2 份那條的突變分早晚，檢驗「1 份那條 = 早期 + 晚期 ÷ 2」 | 同上 |
| `prcgap_hap_snv_ratio.py` | PRCGAP 公開結果：8 株逐染色體與拷貝數相同區段的兩條 SNV 比較，附圖 | `lab_report/hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio/` |
| `prcgap_snv_vs_hap_depth.py` | PRCGAP 8 株：SNV 密度和該 haplotype tumor depth 的關係（bin 分組、同區段兩條配對回歸），附圖 | `lab_report/hp_snv_ratio/2026-11-10_prcgap_snv_vs_hap_depth/` |
| `snv_hp_independence.py` | COLO829、HG008：相鄰 SNV 落在同一條 HP 的比例，依距離和打亂基準比較 | `lab_report/hp_snv_ratio/2026-11-07_snv_hp_independence/` |
| `plot_snv_hp_independence.py` | 上一支的圖 | 同上 |
| `hg008_giab_hap_concordance.py` | HG008：比較 PRCGAP 和 GIAB 的單倍型判定，每條染色體可整條對調 | `lab_report/hp_snv_ratio/2026-11-07_hg008_giab_hap_concordance/` |
| `hg008_hap_snv_density.py` | HG008 官方 benchmark：兩條單倍型的 truncal SNV 密度，用官方 CN 軌道定義留著的片段，附圖 | `lab_report/hp_snv_ratio/2026-11-06_hg008_hap_snv_ratio/` |
| `pcawg_truncal_by_histology.py` | PCAWG open 表：各癌別 clonal SNV 比例（min、P10、IQR、中位數、P90、max），全部與 nrpcc ≥ 10 兩組 | `lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/` |
| `pcawg_truncal_vs_subclones.py` | PCAWG open 表：clonal SNV 比例 vs subclone 數，依 nrpcc、突變量分層，癌別內 Spearman＋permutation，輸出 TSV 與 SVG（純 Python） | `lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/` |
| `tracerx_truncal_vs_subclones.py` | TRACERx421：truncal 比例 vs subclone 數，依區域數、purity、TMB 分層與偏相關，樹形、clonal driver；也提供共用統計函式（permutation、偏 Spearman） | `lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/` |
| `tcga_raynaud_truncal_vs_subclones.py` | TCGA Raynaud 2018 S1：同樣統計（載入上一支的函式） | `lab_report/sim_vs_real/2026-11-28_tcga_raynaud_truncal_vs_subclones/` |
| `truncal_vs_treeshape.py` | TRACERx421（樹邊算 Tree score）＋TCGA Raynaud S1：樹形類別 vs truncal 比例，癌別 × clone 數分層檢定 | `lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/` |
| `morita_truncal_vs_treeshape.py` | Morita 2020 單細胞突變樹＋bulk VAF：樹形類別 vs truncal，沿用 `truncal_vs_treeshape.py` 的分類與檢定 | `lab_report/sim_vs_real/2026-11-30_morita2020_truncal_vs_treeshape/` |
| `liu2020_truncal_vs_subclones.py` | Liu 2020：同一腫瘤內、跨 pipeline 的 clone 數 vs clonal 比例 | `lab_report/sim_vs_real/2026-11-28_liu2020_truncal_vs_subclones/` |
| `liu2020_pipeline_effect.py` | Liu 2020：同一腫瘤跨 16 條 pipeline 的 subclone 數、truncal 比例範圍，單一因子配對差，變異比例 | `lab_report/sim_vs_real/2026-12-06_liu2020_pipeline_effect/` |
| `five_datasets_truncal_method_check.py` | 五組資料：排除 0 個 subclone 後的 ρ、PCAWG consensus vs CliPP、TRACERx 全部區域 vs 抽 2 區 | `lab_report/sim_vs_real/2026-12-06_five_datasets_method_check/` |
| `sc_panel_export.R` | 把單細胞 panel 資料的 RDS／RData 轉成 TSV（Miles、Morita） | `lab_report/sim_vs_real/2026-11-28_*_sc_truncal_vs_clones/` |
| `sc_truncal_vs_clones.py` | 單細胞資料：每腫瘤 truncal 比例 vs clone 數、bulk 對照、作圖（統計函式沿用 tracerx 腳本） | 同上 |
| `diplosim_truncal_sweep.py` | 只讓 `prop_truncal_snvs` 從 U(LO, HI) 抽，其他參數固定，跑一段 seed，記拓樸、subclone SNV 數與 CCF（輸出讀完即刪） | `lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology/` |
