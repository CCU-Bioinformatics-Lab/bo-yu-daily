# autoexp 20261208b

使用者授權（2026-12-08 17:57）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-09 08:00**。

## 目標（使用者 2026-12-08）
1. haploclone（預設 HP 預先分群）在 5 clone 時找回 clone 數。上一輪：depth 60 時 3/20；把 CCF 差 < 0.05 的真值 clone 視為一群也只有 8/20；depth 240 剩下的失敗全是 CCF 差 < 0.05、CCF < 0.05 或 SNV < 15。
2. diplosim 產生的樹與 bulk 資料更接近真實腫瘤。上一輪：總 VAF 直方圖 HCC1395 在 purity 0.97 時 KS 0.063（像），HG008 KS 0.105（不像；VAF 0.85–0.95 過量、≥ 0.95 不足）。
- 評估單位：目標 1 是一棵模擬樹；目標 2 是一株真實細胞株（HG008、HCC1395 調參；COLO829 保留）。

## 三條線
- 主線（目標 1，延續上一輪最好的方向：HP 預先分群）：在「可偵測」的 clone 上打少切。候選：參數 bootstrap 似然比選群數（上一輪借來沒做）、用相容集合約束群數、分群後合併／拆分的檢定。
- 第二線（目標 2）：模擬器逼真度。先對 HG008 的 VAF 形狀找機制（上一輪意外 5），再看模擬的 clone CCF 間距是否比真實腫瘤擠（連目標 1：如果真實腫瘤很少出現 CCF 差 < 0.05 的 clone，5 clone 的難度部分來自模擬設定）。
- 探索線（對比探勘）：5 clone 時「找回」與「沒找回」的 clone，在原始 HP 計數上（每個 SNV 的 HP1/HP2 alt/ref）逐項量差異，看除了 CCF 以外有沒有可用的訊號。
- 上一輪「大膽但沒做」的處理：參數 bootstrap 選群數 → 主線；AU／RELL 樹形支持度 → 不做（評分已改相容集合，排在後面）；把預先分群搬進 haploclone → 已完成；COLO829 驗證 purity → 第二線的保留集。
- 使用者給的方向：模擬器接近真實腫瘤；haploclone 繼續解決 5 clone。
- 新機制試探：每 3 小時至少 1 個。

## 資源
- 同時程序上限：20；12-08 17:58 起放寬到 60；18:24 起單一 job 30（三組預先分群各 20，每個是單執行緒、短時間；開場負載約 25）（伺服器 112 核、多人共用，開場負載約 25–50；上一輪曾升到 180）。
- 計算量：預先分群（numpy）每棵樹約 3 秒；haploclone `-c`（-n 30000、8 chains）每次約 7 秒；A1 全程取樣每次約 11–25 分鐘（只在必要時跑）；diplosim 一棵樹 < 0.1 秒。記憶體不是限制。
- 磁碟上限（新產物總量）：50 GB（/bip8_disk 剩約 1.9 TB）；trace 目錄不進 git。

## 規則
### 這次放寬的階段性限制
- 無（CLAUDE.md 已在 2026-12-08 精簡）。

### 硬限制（不放寬）
- 不 push、不合併；main_work commit 只在 branch `autoexp/20261208b`；haploclone、diplosim 的改動各開新 branch（haploclone 用 worktree，原目錄 exp/float-variants 的未 commit 修改不動）。
- haploclone、diplosim 的預設輸出要改時，用旗標切換或寫清楚理由，並跑 `cargo test --release`。
- 不 commit 論文全文、PDF、金鑰、個人資料。輸入資料唯讀。不刪檔（權限擋下）。
- 執行 numpy 腳本不加 `python3 -I`（讀不到 numpy）。

## 回溯
- 起點：tag `autoexp-start-20261208b`；commit 都在 branch `autoexp/20261208b`。
