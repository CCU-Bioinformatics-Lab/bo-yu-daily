# 研究問題現況（論文 ↔ 實驗）

每個研究問題一段：目前結論、文獻證據（`research/`）、實驗證據（`lab_report/`）、狀態。數字取自連到的 README，細節以那裡為準。新增實驗或調查時，在對應問題加一個連結；結論改變時改這裡。建立：2026-11-24。

**autoexp 實驗：** 每次的紀錄、branch、main_work 外的資料位置見 [`../lab_report/autoexp/README.md`](../lab_report/autoexp/README.md)；各問題下的「autoexp」段落是結論。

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
- **方法合理性：** [somatic 錨點轉座標合不合理](hp_block_orientation_review_2026-11-26.md)：對齊 block 是分相 benchmark 慣例，但慣例用 germline 錨點；我們用 truncal somatic SNV 當錨點，97.7% 主要說明相對位置一致，不能代表 LOH／CN 區，也不是親源證據。〔程式〕〔推論〕
- **實驗：** [主幹 SNV 對的相對關係](../lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/README.md)、[1+1 區逐 SNV](../lab_report/hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance/README.md)、[全基因組逐 SNV](../lab_report/hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance/README.md)、[97.7% 一致率怎麼來（HP 編號轉座標）](../lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin/README.md)
- **狀態：** HG008 支持；其他腫瘤未查。

## Q4 diplosim 產生的資料和真實資料多接近？

- **結論：** 計數層大致落在真實範圍內，但模擬比真實乾淨：深度 VMR 模擬約 1，HG008 4.66、HCC1395 5.7；模擬 read 全部有 HP。資料相似不能證明樹或演化過程（N3）。〔實測〕領域裡沒有公認的模擬器標準。〔論文〕
- **文獻：** [模擬器驗證方案](literature/surveys/sim_validation_methods_2026-11-18/summary.md)、[CONIPHER 類模擬器怎麼驗證樹與 bulk 資料](literature/surveys/sim_tree_bulk_validation_2026-12-07/summary.md)（作者都只驗重建能力，逼真度只靠輸入端抽參數；定量比較前例在演化模擬文獻）、[模擬器假設的文獻根據](literature/surveys/sim_standards_2026-11-19/summary.md)、[truncal 比例來源](literature/surveys/truncal_fraction_2026-11-21/summary.md)、[速率、timing 與 truncal 比例](literature/surveys/truncal_rate_timing_2026-11-26/summary.md)（速率固定時不改比例，timing 與速率變化才改）、[用 long read／單細胞驗證 truncal 範圍](literature/surveys/truncal_fraction_sc_longread_2026-11-27/summary.md)（每株約 0.6，資料不夠組成分布）、[truncal 比例 vs subclone 數總結](literature/surveys/truncal_vs_subclones_2026-11-28/summary.md)、[單細胞方向總結](literature/surveys/truncal_vs_subclones_sc_2026-11-28/summary.md)、[long read 線](literature/surveys/truncal_vs_subclones_longread_2026-11-30/laneD_longread.md)、[truncal 比例 vs 樹形類別](literature/surveys/truncal_vs_treeshape_2026-11-30/summary.md)（比例相近時多種樹形都出現；固定 clone 數後只有弱相關）（在已查範圍內沒有 long read 直接量測或可算資料；L02 是短讀 SV 的同方向報告）（4 資料集穩定負相關；沒有論文直接量過；重建方法、算術定義、生物 sweep 都能產生，分不開）、[HG008 演化樹背後的演化知識](hg008_evolution_knowledge_2026-11-26.md)、[讓模擬更真實：演化與觀測過程](tumor_evolution_processes_for_sim_2026-11-26.md)（98% 是「bulk 1+1、只算主線」的比例；瓶頸與選擇、偵測極限、只抽 8 顆細胞三個解釋證據最多）、[PhyClone 相關 29 篇與 autoexp 方向（12-09）](literature/surveys/phyclone_connected_2026-12-09/summary.md)
- **實驗：** [HG008 HP 與計數](../lab_report/sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic/README.md)、[純腫瘤 VAF](../lab_report/sim_vs_real/2026-11-19_pure_tumor_vaf/README.md)、[HCC1395 1+1 區](../lab_report/sim_vs_real/2026-11-21_hcc1395_vs_diplosim_1p1/README.md)、[A1：開 CN 後新舊模擬器 vs 三株細胞（總 VAF、HP 層）](../lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/README.md)、[HG008 參數輸入 diplosim](../lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/README.md)、[PCAWG 各癌別 truncal 比例](../lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/README.md)、[只調 truncal 比例的樹拓樸](../lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology/README.md)、[truncal 比例 vs subclone 數（控制偵測力、突變量、癌別）](../lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/README.md)、[TRACERx421](../lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/README.md)、[TCGA Raynaud](../lab_report/sim_vs_real/2026-11-28_tcga_raynaud_truncal_vs_subclones/README.md)、[Liu 2020 方法效應](../lab_report/sim_vs_real/2026-11-28_liu2020_truncal_vs_subclones/README.md)、[Liu 2020 換哪一步影響最大](../lab_report/sim_vs_real/2026-12-06_liu2020_pipeline_effect/README.md)、[五組資料的定義效應與換方法](../lab_report/sim_vs_real/2026-12-06_five_datasets_method_check/README.md)、[Miles 2020 單細胞](../lab_report/sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones/README.md)、[Morita 2020 單細胞＋bulk](../lab_report/sim_vs_real/2026-11-28_morita2020_sc_truncal_vs_clones/README.md)、[同癌別同 truncal 下的樹形類別（TRACERx＋TCGA）](../lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/README.md)、[Morita 單細胞樹形 vs truncal](../lab_report/sim_vs_real/2026-11-30_morita2020_truncal_vs_treeshape/README.md)、[單細胞 colony 樹 trunk vs 樹形（MPN、CML）](../lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml/README.md)
- **12-10 更新（autoexp 20261210）：** 樹：和 TRACERx、Morita、Miles、PCAWG、TCGA 比，差距大多來自各資料的觀測方式，CONIPHER 生成器不用改；單樣本 bulk 的 subclone CCF 落在約 0.2–0.64。bulk：6 株 ONT 細胞株；攜帶 HP 上的 ref 有讀錯（位點層級、隨 homopolymer 增加）與真的未突變分子（HP1）兩種；新 opt-in 旗標組合跨株對上主幹 hVAF、深度離散、HP 錯標、共現讀長。〔實測〕[報告](../lab_report/sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/README.md)
- **12-11 更新（autoexp 20261210b）：** 逐項消融：會改變 haploclone 建樹的只有攜帶 HP 上的 ref 讀數（純樣本切開主幹）、HP 內過度離散 ρ（多切）、錯標（小）；深度起伏（20–60×）、讀長、cis 聚集沒有可重現的影響。HG008 上一輪的離群是表格沒濾鹼基品質（**修正上一輪「HG008 校準不能轉到他株」**：同流程後可轉）。拷貝數增加前的突變比例依株 0.1–0.9（diplosim 固定約 0.5）。使用者 12-11 決定：下一輪雜訊縮成一個參數 ρ（從生殖系位點估），主線改做拷貝數＋純度。〔實測〕[報告](../lab_report/sim_vs_real/2026-12-10b_noise_ablation/README.md)
- **狀態：** 進行中（11-18 待辦 1）。

## Q5 加 HP 能讓 haploclone 重建得更好嗎？（模擬）

- **結論：** 單純條件（3 群、1,000 SNV、60×、purity 1.0，20 棵樹）下，clone 數對的樹從 6／20 增加到 13／20。多找回的多是 CCF 偏高的子 clone；樹形判斷沒有比「全猜直線」好。當時的做法下，CCF 差 < 0.1 的群加不加 HP 都分不開；改用 HP＋read pair 聯合分群與排樹後，無讀錯時兄弟和貼主幹的多數分得開，父子仍大多不行（見下方「12-22 結論」）。〔實測〕
- **文獻：** [PhyClone 原版分析](phyclone_research/summary.md)、[方法調查](literature/surveys/methods_survey/summary.md)、[PhyClone 相關 29 篇與 autoexp 方向（12-09）](literature/surveys/phyclone_connected_2026-12-09/summary.md)
- **實驗：** [單純條件基準](../lab_report/haploclone_reconstruction/2026-11-20_pure_tumor_baseline/README.md)、[HP 對 base（5 群）](../lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base/README.md)、[一次改一個參數](../lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat/README.md)、[增益與 CCF](../lab_report/haploclone_reconstruction/2026-11-16_hp_gain_by_ccf/README.md)
- **12-11 更新（autoexp 20261210b，PCAWG 型模擬：40×、純度 0.5–0.9、CN 1+1）：** 不用 HP 時 CCF ≥ 0.5 的子克隆幾乎都併進主幹（大半是資訊極限）。HP 讓 CCF 0.5–0.8 的子克隆（群純度 ≥ 70%）1→18／60（無雜訊，其中預先分群本身貢獻 1→4）；加逼真雜訊後只剩 8／60，多切來自 ρ；80× 加深讓回收上升但多切暴增，80×＋`--precluster-rho` 回收最好且不多切（兩組各 30 個腫瘤重現）。〔實測〕[報告](../lab_report/sim_vs_real/2026-12-10b_noise_ablation/README.md)
- **12-11 更新（autoexp 20261211，拷貝數 × 純度 0.3–0.9，保留組 160 棵／情境）：** 1+1、一般增加流失、拷貝中性 LOH 下，HP 分相＋分相拷貝數讓更多樹分對群數（比 PyClone-VI 總讀數 +0.11–0.30；同一分群程式只差 HP +0.08–0.17，子克隆純找到較多的樹 18–26 vs 0–2）；加 ρ 0.01 仍成立。量級打折：群數對的樹約一半群成分不對。50% 讀數隨機未分相時優勢消失（成片段未分相則大致保留）；在輸入端把未分相讀數二項分配回單倍型可救回約一半。全基因組加倍時所有做法都失敗（haploclone 預先分群沒有單拷貝單倍型可擬合）。共現只多對 2–4 組群對。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-11_cn_purity_longread/README.md)；haploclone 改進清單（5 項，未改）：[`haploclone_improvements_2026-12-11.md`](haploclone_improvements_2026-12-11.md)
- **12-11 更新（autoexp 20261211b，subclone 拷貝數＋設計樹）：** subclone 自己有增加流失／拷貝中性 LOH 時 HP 仍有用（保留組嚴格一對一 F1 vs PyClone-VI 14 vs 1、9 vs 0／160；同程式只差 HP 也顯著），但完全分對只有 5–9%；subclone 加倍與主幹加倍所有方法都失敗（主幹加倍到 200× 只用總讀數仍 1／180 子克隆，HP＋片段狀態 40／180）。HP 約等於多 25–50% 深度（同程式抽樣；100× 總讀數勝 40× HP）。ceil 整數拷貝數讓 subclone LOH 位置 SNV 約 75% 錯分；片段狀態（狀態＋比例）修正後 HP 優勢回來，但和 haploclone 預設打平。同讀數共現分群在嚴格標準下沒有可靠增益（只讓主幹不被切開）。主幹加倍：片段狀態＋subclone 多重性限 1＋等位拷貝數上限（外部 `mclust8.py`）在 200× 能分對群（新 seed 設計樹一對一 44／60；不用 HP 的公平版 47／60，verify_4）→ 關鍵是多重性模型不是 HP；HP 只在 100× 小幅有利；40× 0；樹形多半仍錯（單樣本歧義）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-11b_subclonal_cn_design_cooc/README.md)
- **12-12 更新（autoexp 20261211c，long read 哪些特徵勝過加深）：**
  - **同讀數 SNV 配對**：群已知時，haploclone 加配對項讓單樣本樹形全對約翻倍（保留組 26 → 48／80，每 Mb 5 個 SNV；40–60× 也成立）；300× 不加配對不增加。獨立驗證通過：打亂配對後增益消失；對 0.5–2% 讀數錯誤、ρ 0.01、2–20% 相位切換錯誤穩健。
  - **推論群端到端**：在可辨識真值計分下（CCF 差 < 0.1 的親子 clone 併成一個），新 40 個設計上 14–16 → 24–30／80（以設計計 16:0）。但增益主要是修正 haploclone 在歧義時偏好直鏈的預設：直鏈／分岔各半時，和固定的「盡量分岔」規則打平（19:14，不顯著）。
  - **CCF 相同（差 ≤ 0.03）的兄弟 clone**：1000× 也分不開；配對在 100× 不用真值標籤就偵測得到「第二個 clone」（每 Mb 20 個 SNV 97%、5 個 53%）。偽陽性：模擬 0／158，HG008 0／1154（加四個過濾）。但配對不能指派 SNV；以「旗標＋1 群」修群數在新 seed 上不成立。
  - **讀長**：分岔樹上配對不足是因為兄弟之間沒配對（每 Mb 5 個 SNV 時 52%）。固定深度下讀長有用：80 kb 40× 對 20 kb 40× 13:0。但 80 kb 40× 沒有顯著勝過 20 kb 100×（7:3）；HG008 等效 37 kb 40× ≈ 20 kb 100×。
  - **其他**：
    - 拷貝數準確度不是 long read 優勢（模擬與 CASTLE 5 株：同工具 short vs long 4.7%）。
    - HP 在分群層級約 1.5–2 倍深度。
    - 瓶頸是分群的資訊極限：真參數也只有 23／80 一對一。
  - 〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12_longread_features_vs_depth/README.md)
- **12-12 更新（autoexp 20261212，分群還能改善多少）：**
  - 瓶頸是 VAF 的資訊量：真參數硬指派和推論一樣（4／20）；給真 K 也只有 3／20；改指派規則、AIC／ICL 都沒用。
  - clone 專屬 signature（TRACERx421 實測權重）0 增益：同腫瘤各 subclone 的 signature 太像。
  - **HG008 真實 long read：帶突變的 read 的甲基化標出一條支系**（E 支 PacBio +0.031、ONT +0.048，兩平台、獨立驗證）；平移沿支系繼承，分不開 VAF 接近的 clone；模擬加進分群只有小而不顯著的增益（依設計 4:0）。
  - **subclone 拷貝數片段比例 φ 當群中心**：φ 精確時保留組一對一 56 vs 43／160（設計 8:1）；每片段 φ 誤差 0.03 就反轉（36 vs 46）。真實工具做不到：CASTLE 5 株兩邊都判 subclonal 的片段，φ 差 SD 0.03–0.12。
  - 〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12b_clustering_information/README.md)
- **12-12 更新（特徵檢查 1，固定參數 3 clone、1000 SNV、40×、purity 1、無雜訊；樹形平衡 直線 25＋分支 25，CCF 不設限）：** 整棵樹全對 不給 HP 4／50 → 給 HP（haploclone 預設預先分群）19／50（p 0.0015），HP 留下。直線樹 1 → 16／25，**分支樹 3 → 3／25**：HP 救回分群（分支樹 15 棵一對一），但 12 棵兩個兄弟 subclone 被排成上下 → 下一個檢查讀數配對。不給 HP 時失敗 46 棵中 38 棵是群數太少（3 併 2）。「給 HP」同時含預先分群，兩者分不開。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp/README.md)
- **12-12 更新（特徵檢查 2，同 50 棵＋20 kb read、每 Mb 5 個 SNV）：** 給 HP 再加讀數配對，整棵樹全對 19 → 28／50（9:0，p 0.004），分支樹 3 → 10／25；配對只修樹形，分群不變（親子 CCF 太接近 0／4 救回）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12d_feature_eval_pairs/README.md)
- **12-12 更新（特徵檢查 3，拷貝數區域：同 50 棵＋主幹 gain 50%／loss 30%）：** 整棵樹全對 不給 HP 5 → 給 HP 14（p 0.035）→ ＋讀數配對 24（p 0.002）／50；1+1 是 4／19／28。HP 效果變小：掉分的 SNV 有 70% 在 gain 片段（份數 1 或 2 換算錯）；讀數配對照拷貝走仍有用（分支 2 → 10）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12f_feature_eval_cn/README.md)
- **12-12 更新（拷貝數區域＋`--precluster-segstate`）：** 預先分群改用片段狀態模型後，分群一對一 27 → 34／50（p 0.039），整棵樹全對 給 HP 14 → 21、＋讀數配對 24 → 29（1+1 是 19、28）→ 拷貝數區域的掉分主要是份數換算，segstate 補得回來（整棵樹的提升 p 0.09–0.18，方向一致）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12f_feature_eval_cn/README.md)
- **12-13 更新（autoexp 20261212b，1+1 固定參數下失敗的樹）：**
  - 責任：基線（3 seed 多數決）25／50；給真值分群 38 → 分群錯 13、排樹錯 12（10 棵兄弟被排成上下）。群層級多數可辨識（46／50），但真參數逐 SNV 指派一對一只有 37／50 → 分群失敗是逐 SNV 指派的資訊極限。
  - **排樹**：真值分群下，20 kb、每 Mb 5 個 SNV 時約三分之一的樹樹形後驗約各半（原理上分不出）；haploclone 打平時選直線。讀長 100 kb、每 Mb 25 個時真值分群 48／50。
  - **真實密度（20 kb、每 Mb 5 個）**：從頭重做的推論（窮舉樹形＋配對對群標籤求和）保留組 94 vs 85／150（p 0.049；讀錯 1%、alt ≥ 2 也成立；脆弱，主要修正偏直線）。
  - **高密度（100 kb、每 Mb 25 個）**：配對參與逐 SNV 指派（M4）＋依配對拆群（M9）：三個保留組勝 haploclone；混合 3／4／5 clone 保留組群數對 47 → 66／120（p 0.002）、全對 31 → 37。已移植進 haploclone branch `precluster-pairs-20261212b`（`--precluster-pairs`、`--precluster-pairs-split`，預設關）。
  - **5 clone**：預先分群幾乎全部少切（群數對 3／50）；VAF 上限 3／50；M9 隨配對密度上升（每 Mb 25／50／100 個：全對 2／8／16 of 50）；真實密度無解。31％的 5 clone 樹含原理上看不到的 clone（< 5 個 alt ≥ 2 的 SNV）。
  - 評估：模擬保留 0 alt SNV（基線多算約 4／50）；使用者的相容集合評分在同 K 資料上主要量群數（瑣碎規則可鑽）；haploclone 少數 seed 會卡住。
  - 〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-12g_1plus1_failures/README.md)
- **12-13 更新（autoexp 20261213，1+1 只有 SNV＋真實假 SNV）：**
  - 雜訊校準（HG008，ClairS T/N，NIST 1+1）：假／真 0.153（tumor-only ClairS-TO 1.81）。真實假 SNV 大多只在一條 HP（有分相 alt 的 12–20% 跨 HP）、成簇（658 個來自約 42 個 100 kb 區，像旁系同源錯比）。
  - 加入校準後的假 SNV，整棵全對 18 → 7／120（全濾掉上限 16）。
  - **HP（alt 跨兩條 HP）過濾沒用**：真實只濾 5%（區層 17%），套回模擬保留組 8 vs 8／240；即使假想 75% 跨 HP 也只 10 → 11–12／120。原因：低 VAF 假 SNV 的 alt 幾乎沒分相、旁系同源區 HP 標籤等於 alt 那份序列。
  - **read 層特徵有用**：alt 在 read 末端（真實濾 78%、區層 60%，誤刪真 4%）套回模擬，保留組 8 → 17／240（11:2，p 0.023，獨立驗證）；成簇、錯配率同方向。HP 唯一有資訊的是「alt 沒被分相」，但凍結規則誤刪真 18%，樹沒變好（7 → 7）。
  - 〔實測〕[紀錄](../autoexp/20261213/REVIEW.md)
- **12-14 更新（autoexp 20261213b，1+1 只有 SNV：多 SNV read、甲基化、SV，以及配對的可辨識性）：**
  - **使用者三個方向**：甲基化的群平均在單一樣本裡分不出樹形（每群 tumour mean = φ·alt + (1−φ)·ref，K 群 K 個自由數；獨立驗證）；SV 真實數量太少（HG008 每 100 個 subclonal SNV 約 2.6 個 SV，8 棵排樹失敗樹 0 棵多出連結）；≥ 3 SNV 的 read 多是同一事件（DBS、APOBEC 群聚，同分枝同 HP），沒有配對以外的資訊。〔實測〕
  - **可辨識性（真參數上界，獨立驗證）**：保留組 120 棵（3／4／5 clone）只用 VAF 可辨識 46；加同讀數配對 61（20 kb）／72（36 kb）／79（111 kb）；加真實讀錯（HP 錯標 0.2%、配對讀錯 2.6%）後 41 → 64／73。基線（haploclone）失敗的 93 棵中 73 棵含只看 VAF 看不見的 clone。〔實測〕
  - **方法 SC7**（新寫的似然法：配對進群數選擇、逐 SNV 指派與列舉樹；讀錯率取生殖系 SNP 可量的總錯誤）：第三保留組（真實錯誤）PacBio 型全對 22 → 32／120（10:0，p 0.002，獨立驗證）；ONT 型 22 → 26（未過），群數對 35 → 65。無錯版（SC4）在乾淨模擬上群數 41 → 64，但 0.2% HP 錯標就讓它多切 → 錯誤率校準是必要條件。〔實測〕
  - **真實資料**：HG008 ONT 自己 HP 上 ALT→REF 讀錯約 2.6%（生殖系雜合 SNP 不用標籤量得到；PacBio 0.38%；集中在 BQ < 20 與同聚物），diplosim 原本沒有這種錯誤（branch `read-error-20261214` 已補）。L111 在 bulk 的 CCF 約 0.97（不是 0.93）；遮掉 BQ < 20 或用 PacBio 後錯誤 < 1%，但 L111 仍分不出——每個 SNV 自己 HP 深度約 20，是逐 SNV 資訊上限。〔實測〕
  - 〔實測〕[紀錄](../autoexp/20261213b/REVIEW.md)
- **12-15 更新（autoexp 20261214，1+1 只有 SNV，接近真實的 ONT 錯誤）：**
  - **舊模擬偏樂觀**：真實資料的 VAF 與同讀數配對來自同一批 read，舊 diplosim 分開抽樣；改成同一批 read 後，同錯誤率下 SC7 全對 32 → 23、多切 4 → 17（PacBio 型 34 → 23）。原因是 VAF × 配對把同一條 read 算兩次。上一輪 SC7 的 PacBio 保留組通過是在舊產生方式下量的。〔實測〕
  - **真實 ONT 讀錯結構**（HG008 生殖系雜合位點）：約 7% 的 read（平均 BQ < 20）錯誤率 14–26%，其餘 1.4%／0.3%；同一 read 兩點同時錯是獨立的 3–4 倍。truncal VAF 分散度 2.75 倍（PacBio 7–12 倍），主要是少數離群位點；生殖系位點更分散（約 6 倍超額變異），不能拿來量 somatic 的位點變異。diplosim 已補（預設關 branch：badreads、sitedisp、readseed）。〔實測〕
  - **方法 A7**（SC7＋一致 bootstrap＋保持大小標籤＋位點錯誤變異的 beta-binomial VAF，Rv 用有標籤的參考樣本每平台量一次）：第三保留組（新樹、Rv 4.72 參考校準）全對 SC7 10 → 25／120（16:1，p 0.0003），相容集合 44 → 48；第二保留組 9 → 24。代價：5 clone 樹少切（群數對 19 → 9，40× 資訊上限；80× 時兩指標都贏）；Rv 高估 ≥ 2 倍會崩；HG008 的 Rv：ONT 3.86、PacBio 58。只有「一致 bootstrap」算 long read 的貢獻（增益中約 4–14 棵），其他兩項屬一般改進。〔實測〕
  - **沒有幫助**：SV（真實數量 +2）、111 kb（上限 37 → 40）、逐 SNV 甲基化（校準後上限 −1）、過濾壞 read、改群數準則或解碼（只在多切／少切之間移動）。〔實測〕
  - 〔實測〕[紀錄](../autoexp/20261214/REVIEW.md)
- **12-16 更新（autoexp 20261215，1+1 只有 SNV，接近真實的 ONT 錯誤）：**
  - **A7 的校準問題**：位點錯誤較大的突變在配對裡像子 clone，A7 的 bootstrap 沒模擬配對的位點錯誤 → 只有主幹的樹 13／20 被假切（M2 校準後 0／20）；收緊 α 到 0.005 仍 10／20。A7「群數對」的樹有一部分靠假群湊數。〔實測〕
  - **校準後同讀數配對有用**：M2 下 VAF-only → 有配對，保留組全對 19 → 37／120（19:1）、調參組 21 → 29；80× 時 +19；15 kb 讀長幾乎無增益。只用 VAF 時全對不隨深度變好（位點錯誤封頂）。〔實測〕
  - **真實位點錯誤 = 低變異＋約 1% 離群**（HG008 ONT truncal；**12-19 更正：真 1+1 只有 0.4%，其餘是 2+0 區域**），比原模擬的 Gamma 多約 10 倍離群；diplosim `siteout-20261215`（預設關）。此雜訊下 M2b（離群混合零分布）保留組全對 A7 13 → 22（9:0）、第 3 份新樹 17 → 25（9:1）→ 採用；刪減版（只有配對位點元件）未通過（只在真實型雜訊；Gamma 型下被相容集合否決）。屬一般改進（校準）。〔實測〕
  - **沒用／資訊上限**：HG008 乾淨 indel 標記只 +5%；子支系獨有甲基化測不到；108 kb；5 clone 樹被合併的 clone 之間中位 2 條資訊 read；HG008 型主幹偏重 2／30；真實 HG008 上 M2b 與 A7 同樹（0.93 clade 未分出）。〔實測〕
  - 〔實測〕[紀錄](../autoexp/20261215/REVIEW.md)
- **12-19 更新（autoexp 20261218，1+1 只有 SNV，目標：群數穩定全對）：**
  - **沒有做到 50／50，且看來受資料限制**：真實 1+1 讀錯下，HP＋read pair 聯合分群（實驗編號 M6；VAF＋同讀數配對同一個模型，每條 read 只算一次，讀錯放進模型，1% 檢定）固定 50 棵的 5 份 read 群數對 42–44（原做法 12）；41 棵五份全對，7 棵每份都分不開。另一個獨立寫的貝氏做法（B1）也沒有比較好。〔實測〕
  - **新樹**：最後一份保留組（1–5 群混合）80／120，原做法 42／119（59:22，p 4.8e-5）；分得開的 76／81，沒過 95%。4 群 10／33、5 群 1／10，幾乎都是少切。〔實測〕
  - **固定 50 棵分不出方法好壞**：永遠答 3 就 50／50，要和混合群數的新樹一起報。〔實測〕
  - **更正 12-16 的「約 1% 離群」**：大半是複製後才突變的 2+0 區域（PacBio 也看得到）；真 1+1 的 ONT 壞位點是 0.40%（17／4,222），獨立換篩法 0.39%（15／3,884）。〔實測〕
  - **用在真實資料的條件**：真實 HG008 read 只有主幹時，參數沒校準 3／20、用真實資料校準 20／20（同一批位點，偏樂觀）；2% 假 SNV 讓 1 群的樹 20／20 全部多切；壞位點比假設多 2／3 倍時 1 群的樹多切 3／25、12／25。群之間夠開的 4 群樹 14／14 對，CCF 差 .05 只 1／14 → 失敗來自群太近或資料不乾淨，不是群數多。〔實測〕
  - **沒用**：突變類型當標記（HG008 各 clone 類型太像，第 4 棵認出的機會 .54 → .52）。回答「群數範圍」涵蓋真值 113／119，但只剩一個數字時只有 15／19 對。〔實測〕
  - 〔實測〕[紀錄](../autoexp/20261218/REVIEW.md)
- **12-22 更新（autoexp 20261221，CCF 相近的 clone；每組 10 棵、參數隨機含拷貝數與讀錯）：**
  - **沒有解掉，主要是資訊上限**：真實條件下沒有做法贏過基線（D1–D3 基線 7、最佳 9／90；保留組 20 棵新樹 2 vs 3／60）。真值參數下，真分群的 VAF 似然在 24／25 棵樹比少一群的解還差；CCF 差 0.06–0.10 的對也只有 1–3／30 被分開。〔實測〕〔已更正 2026-12-22：本輪模擬輸入有錯（拷貝數捨去成整數、壞位點 1.3% 應為約 0.45%、假 SNV 用暫定值），成績與「資訊上限」待重驗，見 [總索引「已更正的錯誤」](../lab_report/autoexp/README.md)。修正壞位點與假 SNV 後，1+1、purity 1、3 群、CCF 差 < 0.10 的兄弟樹聯合分群做對 14／30（[報告](../lab_report/haploclone_reconstruction/2026-12-22_proof_split/README.md)）。〕
  - **排樹也到上限**：給真值分群時 53／90；錯的 38 個中 35 個在真值 CCF 下也合 sum rule，群之間幾乎沒有 read pair。SNV 密度 ×4（20–40／Mb）時升到 64／87，所以這是 5–10／Mb 下的限制。讀長 ×3、深度 ×2／×4 整棵樹都沒變（14–15）。〔實測〕
  - **真實 long read 是 copy 連鎖**（HG008＋4 株 ONT）：多 copy 區同一對 SNV 不會同時出現 11、10、01；diplosim 舊的逐位置獨立模型不對，已加 `--read-copy-linked`（預設關）。〔實測〕
  - **評估漏洞**：轉檔把平均 CN 捨去成整數；模擬器的精確平均 CN 小數部分幾乎就是子群 CCF（當錨點 19／90，CN 誤差 0.03 就掉到 2）。〔實測〕
  - 〔實測〕[紀錄](../autoexp/20261221/REVIEW.md)
- **12-22 結論（CCF 相近的 clone，固定參數；使用者確認）：** 在固定參數的模擬下（3 個 clone、1000 個 SNV、200 Mb、40×、20 kb、purity 1、全部 1+1），HP 加 read pair 的聯合分群與排樹，能讓更多 CCF 差 < 0.10 的樹得到正確的群數和樹形，主要是兄弟，以及其中一群是主幹的情形。兩群都不是主幹的父子大多仍分不開（例外：子群獨自丟失約 30 Mb 時，加入這項證據後約一半能整棵樹做對，見下方「子群丟失」）；加入讀錯和假 SNV 後，兄弟也只做對約一半，**所以問題尚未解決**。
  - **無讀錯，整棵樹做對的次數**（28 棵 × 5 次；原做法＝HP 分群＋read pair 排樹 → 聯合分群＋聯合排樹）：兄弟 9 → 47／50、其中一群是主幹 24 → 44／50、都不是主幹的父子 3 → 10／40。另有 2 棵小群看得到的 SNV < 5 個，不計。事後分析。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-20_close_ccf/README.md)（`features.txt`）
  - **進步來自哪裡**（拿掉 read pair 後，群數 ≥ 3 的次數）：兄弟 48 → 11／50，靠 read pair；其中一群是主幹 45 → 45／50，靠 HP。〔實測〕同上
  - **不限 CCF 差的 50 棵新樹（無讀錯）**：聯合分群比原做法好已確認（23 棵變好、3 棵變差，p 8.8e-5）；聯合排樹看起來較好，沒有確認（8:2，p 0.11）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-20_joint_fresh50/README.md)
  - **加讀錯和假 SNV（CCF 差 < 0.10）**：兄弟 14／30（10 棵 × 3 次；群數、樹形、CCF 都對）。父子 0／30，但壞位點設 1.3%，比真 1+1 的 0.45% 多，偏悲觀；無讀錯也只有 2／10。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_proof_split/README.md)
  - **父子為什麼有的分得開**（無讀錯）：看「只帶父突變」的 read 有幾條，不是只看 CCF 差。200 棵重抽，0 條 4／84、1 條 8／29、≥ 2 條 87／87 分出 3 群；只改一對 SNV 就能讓結果翻轉。期望條數 ≈ 父子配對數 × 每對約 11 條 read × CCF 差，所以小群 SNV 太少時幾乎沒有證據。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_parent_child_compare/README.md)
  - **沒有 read pair 時**（樹 28 型，無讀錯，探索）：最有希望的是子群自己的拷貝丟失（含 LOH），丟失的 HP 上還有父突變的 read 就證明是兩群，不需要 SNV 靠近；10 Mb 丟失約 93% 有 ≥ 1 個可用 SNV（公式），已放進聯合分群，見下一點。100 kb read 分出 3 群 8 → 27／50，120× 是 19／50。HG008 內層支系沒有共同的丟失，所以不是每個腫瘤都能用。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_no_pair_features/README.md)
  - **子群丟失放進聯合分群**（30 棵新樹，父子、CCF 差 < 0.10，ONT 讀錯＋假 SNV，判準事先寫定）：子群獨自丟 30 Mb 時，整棵樹對（含 CCF）4 → 33／60（p 6.7e-6），真值 2 群的對照多切 13 → 6／60；丟 10 Mb 是 0 → 6／30。丟失 HP 上要看得到約 3 個以上父 SNV 才有用。父群丟失、拷貝數誤差 0.10 沒有明確幫助；沒有丟失的樹 2／30，仍未解決。答對時 SNV 分到父或子的正確率中位數 60%。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_loss_evidence/README.md)
  - **子群自己丟失在真實腫瘤裡很常見**（〔再分析〕12-22）：≥ 30 Mb 在 PCAWG 是 838／1816 個腫瘤（46%；嚴格定義 22–28%），在 TRACERx 是 204／508 條父子邊（40%；clone 組成相同的區域對照 11%）。長度中位數約 95–99 Mb。但丟失比例接近主幹（0.85–0.95）的只有 3%，癌別差很多（食道腺癌 73%、甲狀腺癌 0／47）。只算從 1+1 開始的（12-23 補），TRACERx 肺癌 ≥ 30 Mb 是 1+1 → 0+1 8%、1+1 → 0+2 8%（對照各 3%）；PCAWG 的 Battenberg 從不報兩條 HP 同時改變，數不出 1+1 → 0+2。這是前提的頻率，不是分得開的比例。[紀錄](../lab_report/sim_vs_real/2026-12-22_subclonal_loss_frequency/README.md)
  - **真實資料裡看得到這個訊號**（HG008 bulk，chr7 62.9–74.2 Mb，A 支系丟 hap2）：約 5% 細胞仍有 hap2，上面帶著主幹突變（PacBio 48/60、ONT 17/25、UL 15/22；全部 clone 都丟失的區段 hap2 read 只有 0.03–0.15%）；丟失細胞比例 0.945，和 A 支系的 CCF 0.951 相符。事先定的三個判準有一項差一個位點（9 個，門檻 10）。bulk 的 ClairS 只 call 到 27 個位點中的 7 個，所以只靠 bulk 能不能用還不知道。〔實測〕[報告](../lab_report/hg008_tree/2026-12-22_hg008_loss_signal/README.md)
  - **haploclone 在 HG008 bulk 上還用不到這個訊號**（3 組各約 800–1000 個 SNV；PacBio 116×、40×、ONT 63×）：主幹和 A 支系（CCF 0.95）36 次都沒達到分開的判準，開不開丟失證據一樣。PacBio 116× 只靠 VAF 就找到 CCF 0.92–0.93 的群，但 A 的 SNV 只有約四成歸進去。父群是主幹時，丟失 HP 上的 VAF 和「拷貝數誤報」相同，所以證據有上限（LR 約 10），看到再多主幹突變也沒用；原本推論這是方法缺口；改掉這個上限後 HG008 仍然沒有一份分開（18 份），所以上限不是唯一原因。[報告](../lab_report/hg008_tree/2026-12-22_hg008_bulk_loss_run/README.md)
  - **第二次驗證（60 棵新樹，修正假 SNV 不管拷貝數的模擬錯誤）：** 丟失證據仍然有用：主幹以下的相近父子 1 → 13／30（p 0.0005），子群接近主幹 13 → 31／60（p 0.0013），三種 2 群對照都沒有多切更多。這次修改本身沒有明顯加分（和舊版比 p 0.25、p 1）；答對時接近主幹那群的 30 個 SNV 中位數只找回 9 個。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_loss_model_fix/README.md)
  - **答錯的 17／30 棵為什麼錯**（主幹以下相近父子，子群 LOH 1+1 → 0+1）：主要看子群丟掉的 HP 上有幾個父群 SNV。≥ 7 個時 12／17 對，≤ 5 個只有 1／13。第二個原因是假 SNV：用真值全部拿掉後 13 → 19／30、多切 3 → 0，≥ 7 個的 17 棵全對。這是上限；而且模擬把假 SNV 分散放，真實 HG008 的假 SNV 97% 成簇（約 42 個 100 kb 區），所以傷害可能高估，也比較容易濾掉（未驗證）。程式找到的解分數不比真值差，所以不是搜尋問題。〔實測，同一批樹回頭看〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_l30_wrong_trees/README.md)
  - **沒有雜訊時的上限**（30 棵新樹，無假 SNV、無讀錯；父子、CCF 差 < 0.10）：沒有 LOH 11／30，子群 LOH 30 Mb 27／30（p 3e-5），95 Mb 28／30，2 群對照多切 0／30。30 和 95 Mb 沒有差別（p 1.0）。看得到 1–2 個父群 SNV 就 9／9 答對，有雜訊時要約 7 個，所以目前的瓶頸是雜訊，不是這個特徵。有 LOH 卻不用這項證據會變差（11 → 3、1／30）。突變分到父或子仍然不準（沒有比全放進較大的群好）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-22_loh_length_clean/README.md)
  - **Copy-neutral LOH（1+1 → 0+2）也有用，沒有雜訊**（12-23，另外 30 棵新樹，30 Mb，程式沒改）：沒有 LOH 8／30，1+1 → 0+2 26／30（p 4e-5），同樹的 1+1 → 0+1 28／30（p 0.5，看不出差別）；2 群對照多切 2／30。子群有 2 份的那條 HP 上，父群 SNV 84%、子群 46% 被放進主幹，群數和樹形不受影響。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-23_cnloh_clean/README.md)
  - **LOH 證據對兄弟也有用，沒有雜訊**（12-23，40 棵新樹，主幹下兩個兄弟 CCF 差 < 0.10，其中一個有 30 Mb LOH）：沒有 LOH 13／40，1+1 → 0+1 33／40（p 2e-6），1+1 → 0+2 29／40（p 4e-4），對照多切 0、1／40；群數對時樹形幾乎都對。事後分組，剩下的錯誤集中在兄弟 CCF < 0.2（5／9、2／9 對），≥ 0.3 是 19／21、20／21。突變歸屬仍沒有比全放進較大的群好。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-23_sibling_loh_clean/README.md)
  - **留下的 HP 有 2 份的模型（1+1 → 0+2，沒有雜訊，60 棵新樹）**：那條 HP 上的子群 SNV 被誤放進主幹 43% → 3%（p 5e-13），完全答對 44 → 47／60（p 0.45，不能說變多），對照多切不變。低 CCF（< 0.2）兄弟分不開，多半是檢定需要的分數太高（12 個失敗中 7 個分數約 18 以上），不是搜尋問題；推論是只有 2 群時把真的 LOH 當成誤報，還沒改。〔實測〕〔推論〕[報告](../lab_report/haploclone_reconstruction/2026-12-23_kept_hp_model/README.md)
  - **五組參數、250 棵新樹的獨立驗證（12-23，無雜訊）**：HP＋read pair 聯合分群比只用 HP 分群好，樹形對 102 → 150／250（p 3e-12），clone 數對 129 → 170；進步主要是分群少切變少（98 → 70 棵）。單獨看，purity 0.6 和 500 個 SNV 確認有效；基準、clone 大小更不平均、5 個 clone 方向相同但沒有確認。PhyClone（只用總讀數）用預設 prior 是 50／250，用官方建議 prior 是 12／250（單一樣本會多分）；它的 clone 數對的有 109 棵，輸在分支樹。5 個 clone 仍沒有解決（新版 4／50）。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-23_validation_sets/README.md)
  - **5 個 clone 少分是資訊不夠，不是搜尋問題（12-24，100 棵新樹，無雜訊）**：少分的 70 棵中，從真值起算也沒有一棵過門檻（54 棵連 10% 水準都不到）。被合併的比例隨 CCF 差下降：< 0.05 是 91%、0.05–0.10 74%、0.10–0.20 25%、≥ 0.20 2%。同一批樹換資料量，整棵樹對 40× 10、160× 32（p 2e-4）、80×＋50 kb＋2000 SNV 41／100；SNV 加倍（11）和 50 kb（12）單獨沒幫助。160× 時 CCF 差 ≥ 0.10 幾乎都分得開，< 0.05 仍有 77% 被合併。以前有 ONT 讀錯時，加深 4 倍整棵樹對的棵數沒變，所以這是上限。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-24_clone5_undersplit/README.md)
  - **哪種資料能讓群數對到 95%（autoexp 20261224，混合 3–5 群、1+1、無讀錯；沒看過的 300 棵）**：還沒有。40× 142（47%）→ ＋1000× short read 229 → 100 kb＋3000× short read 257 → 40× 找突變、再用 100 kb read 加深到 300× 263（88%，95% 信賴區間 84–92%）；SNV 改成 2000 個（原本 500／1000）是 265，但樹也跟著換了，只能比總數（差 +0.7 個百分點，−4.5 到 +5.9），加倍有沒有幫助還沒有答案。1000× 在調整用的樹上 281／298（94.3%），沒有用新樹驗證。剩下的錯集中在親子、CCF 差 < 0.02（300× 時 29／49；差 ≥ 0.05 是 138／140）。以上只算看得到的 clone；算進全部 clone 是 224／300。〔實測〕[紀錄](../autoexp/20261224/REVIEW.md)
  - **40× 的新分群（每個群數的樹、CCF、群大小全部加總，選機率最大的群數）比現有做法好，但用處有限**：hold1 123 → 154／300（p 0.0004）；至少 3 條突變 read 才收時 115 → 150／298，再加尾巴突變 126 → 152（扣掉 CCF 接近 0 的假群是 145，p 0.048，勉強）。可是題目只有 3–5 群，現有做法加一條「至少答 3 群」就追平；進步大半來自現有做法太常只答 1–2 群。尾巴突變（不屬於任何 clone 的低比例突變）一多，新方法就沒有優勢；加尾巴成分的模型在 300× 有用（49 → 79／100），在 40× 沒用。〔實測〕[紀錄](../autoexp/20261224/REVIEW.md)
  - **第一段漏掉的小 clone，可以用第二段同樣的 read 找回來（autoexp 20261224，調整用的 298 棵，沒有用新樹驗證）**：40× 找突變（至少 3 條突變 read）時，約四分之一的樹有 clone 沒進清單。加深用的 100 kb read 會順便讀到旁邊，重新找突變後，對模擬的全部 clone 群數對 187 → 230（48 好 5 壞），不用多定序。有尾巴突變時相反：13 → 2／42，幾乎全部多報，所以現在不能用在真實資料。〔實測〕[紀錄](../autoexp/20261224/REVIEW.md)
  - **「至少 3 條才收」的似然要一起管看不到的突變**：不管的話會生出 CCF 接近 0 的假群（約一成的樹）；把群大小放在「被看到之前」就幾乎消失（35 → 2／298，40× 35 → 0／300）。〔實測〕[驗證](../autoexp/20261224/verify_4/REPORT.md)
  - **試過沒用（20261224）**：甲基化把 read 分兩群、甲基化分辨腫瘤與正常 read、每個 SNV 自己的漏讀率、indel／SV 當標記（理想情況 149 → 149／295）、第一段加深到 160×。〔實測〕
  - **不能說成**：「分出正確的 clone 群」，因為群數、CCF、樹形都對時，多數 SNV 常仍標在較大那群；也不能說父子分不開是資訊極限，因為無讀錯時 17 次 read 已能證明是兩群，聯合分群漏掉 7 次。真實資料確認了子群丟失的訊號存在，但 haploclone 在 HG008 bulk 上沒有因此分得更好。
- **狀態：** 進行中。加倍情境 haploclone 已有選用的 `--precluster-segstate`（branch，預設關）。12-14：SC7 在 PacBio 型錯誤下通過保留組（舊產生方式）。12-15：A7（`autoexp/20261214/a7/sc7od.py`）在接近真實的雜訊下通過第三保留組；是否移植進 haploclone、主指標衝突怎麼判、Rv 如何校準，待使用者決定。12-16：A7 的零分布有假切問題，校準版 M2b（`autoexp/20261215/m2/m2b.py`）在真實型位點雜訊下通過保留組；主評估雜訊用哪種、M2b 移植，待使用者決定。

## Q6 HG008 單細胞能獨立建出和 8 株一樣的樹嗎？

- **結論：** 8 株參考樹的 3 層巢狀分枝（111、48、16 顆細胞）有單細胞支持。但只用單細胞獨立建樹時，前兩版沒有完整重現這 3 層；排樹規則有問題，還不能當成兩棵樹不同的證據。〔實測〕
- **文獻：** [公開資料調查](literature/surveys/sc_longread_datasets_2026-10-26/summary.md)、[獨立證據盤點](literature/surveys/independent_evidence_2026-11-06/summary.md)
- **實驗：** [8 株建樹](../lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/README.md)、[單細胞檢查參考樹](../lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md)、[單細胞獨立建樹](../lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/README.md)
- **狀態：** 進行中（11-18 待辦 3）。

## Q7 同一條 read 的共現能幫忙分開 clone 嗎？

- **結論：** HG008 的 SNV 密度（每 Mb 約 5.3 個）下，加共現的上限和只看計數一樣；SNV 密度高很多時才明顯有幫助。模擬的共現偏樂觀。〔實測〕
- **文獻：** [long-read 建樹補搜](literature/surveys/longread_tree_search_2026-10-19/summary.md)、[B04 肺癌 long read 定相](literature/papers/B04_lung_longread_phasing_2022/summary.md)
- **實驗：** [HG008 SNV 對](../lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/README.md)、[共現上限](../lab_report/cooccurrence/2026-11-16_cooccurrence_oracle/README.md)、[3 群群層級](../lab_report/cooccurrence/2026-11-17_clone3_group_level/README.md)
- **12-12 更新（真實 ONT 4 株）：** 有 ≥ 8 條 read 跨過且合法的 SNV 配對，H2009 92.8%、H1437 83.4%、HCC1954 43.1%、HCC1937 33.1% 的真值 SNV 有；違反樹 < 0.1%；覆蓋主要看突變密度，不看拷貝數。〔實測〕[報告](../lab_report/cooccurrence/2026-12-12_real_ont_pair_coverage/README.md)
- **12-17 更新（模擬，3 clone、5 SNV/Mb、20 kb、40×、purity 1、無讀錯；只看群數）：** 群內出現「只帶其中一個 SNV」的 read，且不能用 SNV 分錯群解釋，就多算一群。探索 50 棵 42 → 46（4:0），規則凍結後新的 50 棵 36 → 43（7:0，p 0.016），沒有新增多切。救不了 CCF 很接近、群內又沒有這種 read 的樹；有讀錯時要先加錯誤模型。〔實測〕[報告](../lab_report/haploclone_reconstruction/2026-12-17_bayes_k/README.md)
- **12-22 更新：** 共現（read pair）放進聯合分群後，這個密度下能分開 CCF 相近的兄弟 clone（無讀錯），見 Q5「12-22 結論」。
- **狀態：** 暫停。diplosim 的共現程式 2026-11-18 暫時移除（`diplosim/DECISIONS.md`）。
