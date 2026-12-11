# autoexp 20261211

使用者授權（2026-12-11 09:52）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-11 14:00**（使用者：「先到今天下午 2 點看看，能做多少就做，不用快」）。目標照提案；授權安裝 PyClone-VI 到 `autoexp_20261211_data/venv_pyclone`（裝了 0.1.6，最新版要 Python ≥ 3.12）。

## 目標（使用者 12-11 決定：`autoexp/20261210b/REVIEW.md`「下一輪方向」、記憶 autoexp-next-run-decisions、research-goal-long-read-features、open-all-limits）
- **問題**：在有拷貝數變化（增加、LOH、全基因組加倍、subclonal 拷貝數）且純度 0.3–0.9 的單一 bulk 樣本中，**long read 的特徵**（HP 分相讀數、分相拷貝數、同讀數共現）能不能讓演化樹重建得更好？不限定序平台。
- 雜訊只用**一個參數** ρ（HP 內過度離散，β-二項），直接設定；haploclone 一律給同一個值 `--precluster-rho <ρ>`（真實株 0.01）。不從生殖系位點估。
- 評估單位：一個模擬腫瘤（seed）；真實細胞株只做描述與探索（沒有 clone 真值）。

## 已知背景（每條附來源；沿用／重新檢驗／不管）
- HP 在 CN 1+1、純度 0.5–0.9 時：CCF 0.5–0.8 子克隆純找到 1→18／60（無雜訊），其中預先分群本身 1→4；加雜訊後 8／60（`lab_report/sim_vs_real/2026-12-10b_noise_ablation/README.md` (D)、`autoexp/20261210b/verify_5/REPORT.md`）。**重新檢驗**：拷貝數與低純度下是否還成立，是主線本身。
- 「無 HP」對照必須走同一個預先分群，否則 HP 的效果和「有沒有預先分群」混在一起（verify_5）。**沿用**：見 PROTOCOL 的特徵組 F0。
- 給 haploclone 正確 ρ：多切 20→3／90，純找到不變（同上報告）。**沿用**：所有 HP 組都給 `--precluster-rho`。
- 20261209：subclonal 拷貝數造成多切；整數拷貝數取 ceil 最好；「平均拷貝數 < 1」整數表示不了，正確輸入是「整數狀態＋比例」（`autoexp/20261209/REVIEW.md` 第 10–12、101–102 行）。使用者：拷貝數維持整數（狀態＋比例）。**重新檢驗**：在新的 CN 組合與純度下量多切的來源。
- 突變在增加前的比例：真實株 0.1–0.9，對建樹影響小（低於門檻）（20261210b B5）。**沿用**：`--prop-snv-before-gain` 已在 diplosim main，每棵樹隨機抽 0.1–0.9。
- 共現：5 clone 群對關係錯誤 33→10（20261210b (A)）；HG008 密度下共現上限和只看計數一樣（`research/findings.md` Q7）。**重新檢驗**：拷貝數下（diplosim 現在拒絕 CN＋共現，要補）。
- haploclone 凍結 binary（`haploclone_precluster autoexp-20261209 08a1628`）已有：`--precluster-rho`、CN 感知的預先分群（只擬合單拷貝單倍型，其他用 m／c 指派）、`--precluster-fit-diploid`、`--precluster-ignore-cn`、`--hp-mode a2`＋`--segments`（狀態＋比例）、`--pairs`。**沿用**，不改程式。
- 真實：7 株 ONT 逐位點表 `/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/`（HG008、COLO829）＋ `/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/`；Wakhan CN 段 `/big8_disk/boyu114/benchmark_data/CASTLE/`（每株多組解，要明確挑）。
- 文獻現成方法：PhyClone 官方流程是 PyClone-VI 先分群、再交給 PhyClone（`research/phyclone_research/summary.md`）；DeCiFer／HATCHet 的「整數狀態＋比例」（`research/literature/papers/M19_decifer_2021/`、`M24_hatchet_2020/`）。

## 開場 EDA 已看到的（2026-12-11 09:40）
- 純度 0.3＋全基因組加倍＋30% 增加、10% 流失（4 clone，seed 1）：HP 預先分群把 1,000 個 SNV 全放 1 群（真值 4 clone，其中一個 subclone 362 個 SNV）。原因推測：加倍後每條單倍型 ≥ 2 拷貝，預先分群「只擬合單拷貝單倍型」→ 沒有位點可擬合。→ 主線第一個瓶頸候選。
- 純度 0.3：12% SNV 在自己的 HP 上沒有 alt 讀數（snv_hp＝NA）。
- haploclone base 不預先分群（1,000 個 SNV 直接 MCMC）一棵 > 10 分鐘仍未收斂 → 不能當大量對照；F0 改用預先分群（見 PROTOCOL）。
- diplosim main：有拷貝數時開 `--read-length` 直接報錯（共現只支援 SNV-only）；`--hp-rho` 只在 branch `realism-20261210`，main 沒有。

## 三條線
- **主線：拷貝數 × 純度下，HP 分相（含分相拷貝數）比只用總讀數好多少**
  1. 模擬格：clone 數 3、5 × 純度 0.3、0.5、0.7、0.9 × 拷貝數情境 4 種（1+1 對照；中度：增加 0.3、流失 0.1；重度：中度＋LOH 事件；中度＋克隆全基因組加倍），另加 subclonal 拷貝數（diplosim 預設有，非主幹事件）；深度 40×；ρ 0 與 0.01 兩層。每格 10 棵 × 3 組 seed。
  2. 特徵組（同一棵樹配對）：F0 只用總讀數＋總拷貝數；F1 HP 讀數＋分相拷貝數（haploclone 預設路徑）；F1′ HP 讀數但忽略拷貝數（`--precluster-ignore-cn`，分離「分相拷貝數」本身的貢獻）。
  3. 先看清楚哪幾格、哪幾棵壞掉（多切／少切／主幹切開），找瓶頸；EDA 的「加倍後 1 群」是第一個候選。
- **第二線：補上 diplosim 在拷貝數下的共現與片段狀態，測共現與 A2**
  1. diplosim 新 branch（從 main）：(a) 只搬 `--hp-rho`（一個雜訊參數）；(b) 共現支援拷貝數：每條讀數依細胞抽，該細胞在該位置那條 HP 的拷貝中帶突變的比例決定 1／0；(c) 輸出片段表（每段「整數狀態＋比例」，給 haploclone `--segments`／A2）。預設關、預設輸出逐位元不變、`cargo test` 全過。
  2. 特徵組 F2＝F1＋共現（`--pairs`，`--pair-pool` 預設開）；F3＝F1＋片段狀態（`--hp-mode a2 --segments`）。
- **探索線：真實細胞株的非 1+1 區，和模擬差在哪？**
  - 用 Wakhan CN 段把 7 株位點分到 2+1、2+0、2+2、3+1、1+0 等狀態，逐狀態比真實與模擬（同株深度、純度、主幹比例）的 hVAF 分布、HP 深度比、snv_hp＝NA 比例、主幹多重性；再把真實株的非 1+1 區丟進 haploclone 預先分群，看切法和模擬像不像。廣泛找沒預期到的差異，不是只確認一項。
- 上一輪「大膽但沒做」的處理：
  - `--precluster-rho-germline` 在真實株：**不做**（使用者 12-11：ρ 直接設定，不從生殖系估）。
  - PCAWG 型模擬加 CN 與多樣本：CN 併入主線；多樣本**不做**（單樣本為主，多樣本只當上界，記憶 single-sample-bulk-focus；本輪問題是單樣本的 long read 特徵）。
  - CliPP 在模擬上的上偵測界：放探索線候選；需要裝 CliPP（R），和 PyClone-VI 一起問授權。
- 使用者給的方向：拷貝數＋純度；雜訊一個參數直接設定；long read 特徵不只 HP、不限平台；限制直接放開。
- 新機制試探：每 3 小時至少 1 個。

## 資源
- 同時程序上限：40（112 核，開場負載約 5）。
- PyClone-VI 一棵約 10 秒。
- 計算量：diplosim 一棵 < 0.1 秒；預先分群＋haploclone 每棵約 10–30 秒（EDA 中拷貝數樹預先分群只出 1 群時 < 1 秒）。主線 2 × 4 × 4 × 2 × 30 ＝ 1,920 棵 × 3 特徵組 ≈ 5,800 次，40 程序約 1–1.5 小時。記憶體不是限制（503 GB）。
- 磁碟上限（新產物總量）：30 GB；資料放 `/bip8_disk/boyu114/autoexp_20261211_data/`（/bip8_disk 剩 1.7 TB）。中間檔每個嘗試結束就刪。

## 規則
### 這次放寬的階段性限制
- 無（限制直接放開是預設，見 skill 原則）。

### 硬限制（不放寬）
- **haploclone 只跑不改**：用凍結 binary `autoexp_20261211_data/bin/haploclone_base`；重建問題寫進 REVIEW「給重建軟體的改進建議」。
- diplosim 改動開新 branch `cn-pairs-20261211`（從 main），新功能預設關、預設輸出逐位元不變、`cargo test` 全過；不合併、不 push。
- main_work commit 只在 branch `autoexp/20261211`；不 push。
- 拷貝數維持整數（subclonal＝整數狀態＋比例）。輸入資料唯讀；不重新下載實驗室已有的大型資料。不 commit 論文全文、PDF、金鑰、個人資料。
- 不動 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool` 的未 commit 修改。
- 執行中的 job 用凍結的 binary 副本（`autoexp_20261211_data/bin/`）。

## 回溯
- 起點：tag `autoexp-start-20261211`；commit 都在 branch `autoexp/20261211`（從 main 開），main 不動。
