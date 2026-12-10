# autoexp 20261210b

使用者授權（2026-12-10 17:52）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-11 13:00**。目標照提案；消融經獨立驗證後在 diplosim 新 branch 實作 `--noise-profile ont`（使用者 2026-12-10 17:52 同意）。

## 目標（全部來自使用者 12-10 對上一輪的決定，`autoexp/20261210/REVIEW.md` 檔尾）
- **(A) 每個模擬特徵對建樹的影響（使用者指定必做）**：haploclone 只跑不改；每次只開／關一項雜訊特徵，看群數、主幹有沒有被切開、樹形與群間關係。結果決定 `--noise-profile` 收哪幾項，沒影響的不放。
- **(B) 從真實資料直接學雜訊**：`--noise-from <真實逐位點表>`，模擬位點從真實位點抽雜訊特徵，不用參數化模型；測 HG008 學到的能不能轉到其他株。bulk 加入 COLO829（黑色素瘤）共 7 株；CASTLE 下載完成後用 Wakhan 逐株 CN 段取代平衡區代理。
- **(C) 樹的評估換指標**：S3（最近 CCF 間距）旁邊加「依觀測 N 分層的 subclone CCF 分布」，兩者並列；AML 的 Morita（突變樹）與 Miles（clone 樹）都比、分開報告。
- 評估單位：(A) 一個模擬腫瘤（seed）；(B) 一株細胞株；(C) 一個真實樹資料集。

## 已知背景（每條附來源；和三條線的關係寫在後面）
- 上一輪建議的 bulk 組合（全 opt-in）：ref 讀數 `--hp-ref-leak 0.05 --hp-leak-site-frac 0.2`、`--hp-rho 0.01`、`--depth-nb-k 100`、`--hp-mistag 0.002`、gamma 讀長 `--read-length-shape 2`；保留株主幹 hVAF KS 0.219 → 約 0.06（`autoexp/20261210/REVIEW.md`）。**沿用**為 (A) 的「全開」組合。
- haploclone 在逼真雜訊下預先分群 8–10／10 棵把主幹切成兩群；`--precluster-gate`＋ρ 0.02 只救回 0–6／10（同上「給重建軟體的改進建議」1）。**要重新檢驗**：是哪一項雜訊造成的，就是 (A) 要回答的。
- 攜帶 HP 上的 ref：hVAF 0.7–0.9 是真的未突變分子；≥ 0.9 分不出讀錯或少量真分子；ref 量隨 homopolymer 長度上升（≥ 4 時 2–3 倍）（同上，verify_5）。**沿用**：(B) 的逐位點表要帶 homopolymer 長度，讓 `--noise-from` 能依序列脈絡抽。
- HG008 單株校準的均勻漏讀不能轉到其他株（保留株 KS 0.219 → 0.396）（同上）。**要重新檢驗**：(B) 用學的取代參數化，看轉移是否還失敗。
- 讀長是 gamma（H2009 shape 2、HCC1395 shape 5），固定讀長在超過平均讀長後把共現算成 0（同上 LOG 17:19）。**沿用**。
- 單樣本 subclone CCF 落在約 0.2–0.64；平凡的 Uniform(0.2, 0.6) 和偵測窗一樣好，機制未定（同上，verify_6）。**沿用為 (C) 的平凡對照**。
- 評分：compat_ok＝clone 數對且真值樹形在 sum rule 相容集合內（記憶 scoring-compatible-set；`autoexp/20261208b/score_clusters.py`）；只看 pair 分數會掩蓋切開的 clone（記憶 clone-level-not-pair-scores）。**沿用**。
- 共現相關特徵要開 haploclone `--pair-pool`（使用者 12-10；`--pair-pool` 在 haploclone main 預設開，記憶 cooccurrence-removed）。
- COLO829：ONT_R10 tumor／normal CRAM `/big8_disk/data/COLO829/ONT_R10/COLO829.cram`、`COLO829BL.cram`（GRCh38 no-alt）；phased germline `…/ONT_R10/ClairS_v0_4_1/tmp/clair3_output/phased_output/`；GRCh38 真值 SNV：NYGC NovaSeq `/big8_disk/mingen112/test_data/COLO829_R10/NYGC/COLO-829-NovaSeq--COLO-829BL-NovaSeq.snv.final.v6.annotated.primatives.vcf`（42,993 個 SNV，ClairS 召回 0.88）。COLO829 約 765 Mb LOH（`lab_report/hp_snv_ratio/2026-11-06_colo829_loss_events/`）→ 平衡區要用 CN 段挑。
- 上一輪 6 株真實逐位點表：`/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/`（沿用，不重跑）。
- 文獻現成方法：模擬器逼真度多靠輸入參數取自真實資料（`research/literature/surveys/sim_tree_bulk_validation_2026-12-07/summary.md`）；「從真實資料抽雜訊」對應 empirical/bootstrap 雜訊模型（知識庫內沒有現成工具，開跑後查一次）。
- 差距 < ~0.1 不細調（記憶 simulator-not-overfit）；雜訊旗標要少（記憶 simulator-few-knobs）。

## 三條線
- **主線 (A) 消融**：
  1. 模擬組：N＝3、5 clone；深度 40、60；purity 1；每格 20 棵（seed 固定，所有設定共用同一組 seed 與同一棵真值樹，只差雜訊）。
  2. 設定：無雜訊（基線）、全開、每項「只開這一項」×6、每項「全開但拿掉這一項」×6。6 項＝攜帶 HP ref 讀數（leak＋site-frac）、深度 NB、hp-rho、hp-mistag、gamma 讀長、cis 聚集（`--cis-cluster-frac`，比例從真實 1 kb 同 HP 對量）。
  3. haploclone 凍結 binary，預先分群＋建樹，`--pair-pool` 開；讀長與 cis 兩項另跑 `--pair-pool` 關的對照（看影響是否只經共現）。
  4. 產出：每項的效果量與信賴區間 → `--noise-profile` 收哪幾項。
  5. 階段 2（完成條件：(A) 所有設定都有結果並經獨立驗證）：在 diplosim 新 branch 實作 `--noise-profile ont`（預設關、預設輸出逐位元不變、`cargo test` 全過），只收有影響的項目；各項仍可個別覆蓋。
- **第二線 (B) 學雜訊＋COLO829＋CN 段**：
  1. COLO829 逐位點表（同上一輪 `bulk/worker.py` 流程）。
  2. CASTLE 下載完（job `castle_dl`，約 0.5 MB/s，估 21:30 前完成）→ 解出 Wakhan 逐株 CN 段，重定平衡區，重算 7 株真實統計。
  3. `--noise-from`：先用 Python 後處理原型（模擬位點依 CN 狀態、深度分位、homopolymer 長度分層，從真實位點抽「深度比、攜帶 HP ref 比例、錯標」），比參數化組合；HG008 學 → 其他 6 株驗，逐株留一。原型勝過或持平參數化，才在 diplosim 實作。
- **探索線（對比探勘）**：COLO829（UV 黑色素瘤，C>T 為主）和其他 6 株在原始讀數上的雜訊特徵（攜帶 HP ref 比例、依 homopolymer 長度與三核苷酸脈絡分層）差多少？若癌種／突變脈絡造成的差異大於株間差異，單一 `--noise-profile` 不夠，`--noise-from` 要依脈絡抽。
- **附帶 (C) 樹指標**：寫新評估腳本，S3 與新指標並列；在上一輪的基線與嘗試 1、11 的觀測模型上重算；Morita／Miles 分開報告。不改生成器。
- 上一輪「大膽但沒做」的處理：
  - diplosim 多區域模擬：不做，小樹層只有 18–30 個真實腫瘤，資料不足以分辨（上一輪 LOG 17:20 第 1 項，條件沒變）。
  - longphase-s 讀數層級 HP1-1 標記：放第二線（當 `--noise-from` 的「真分子 vs 讀錯」標籤）；先查本機有沒有 longphase-s，沒有就只用相鄰 SNV 一致性代替。
  - 依 homopolymer 決定位點 ref 讀錯率：併入第二線 `--noise-from` 的分層。
- 使用者給的方向：上面 (A)(B)(C) 全部；AML 兩種樹都比；main_work 先 push（由使用者做，這輪不 push）。
- 新機制試探：每 3 小時至少 1 個。

## 資源
- 同時程序上限：40（112 核、多人共用，開場負載約 6）。
- 計算量：diplosim 一棵 < 0.1 秒；haploclone 預先分群＋建樹每棵約 10–30 秒；(A) 14 設定 × 80 棵（＋對照約 2 × 80）≈ 1,300 次，40 程序約 30 分鐘。COLO829 逐位點 haplotag（約 4.3 萬位點、195 GB CRAM）依染色體平行，估 < 1 小時。CASTLE 解壓 6.7 GB。記憶體不是限制（503 GB）。
- 磁碟上限（新產物總量）：50 GB（/bip8_disk、/big8_disk 各剩 1.7 TB）；資料放 `/bip8_disk/boyu114/autoexp_20261210b_data/`；CASTLE 放 `/big8_disk/boyu114/benchmark_data/CASTLE/`（使用者指定）。中間檔每個嘗試結束就刪。

## 規則
### 這次放寬的階段性限制
- 無。

### 硬限制（不放寬）
- **不改 haploclone**：只用凍結 binary 跑；看到的重建問題寫進 REVIEW「給重建軟體的改進建議」。
- diplosim 改動開新 branch（從 `realism-20261210` 開），新功能預設關、預設輸出逐位元不變、`cargo test` 全過；不合併、不 push。
- main_work commit 只在 branch `autoexp/20261210b`；不 push。
- 拷貝數輸入維持整數。輸入資料唯讀；不重新下載實驗室已有的大型資料。不 commit 論文全文、PDF、金鑰、個人資料。
- 不動 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool` 的未 commit 修改。
- 執行中的 job 用凍結的 binary 副本（`autoexp_20261210b_data/bin/`）。

## 回溯
- 起點：tag `autoexp-start-20261210b`；commit 都在 branch `autoexp/20261210b`（從 `autoexp/20261210` 開）。
