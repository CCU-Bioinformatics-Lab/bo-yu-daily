# autoexp 20261208

使用者授權（2026-12-08 16:50）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-08 18:00**（試跑，約 70 分鐘）。

## 目標
- 主目標（使用者 2026-12-08）：做一個**用 HP 資訊的 long read SNV 預先分群工具**，輸出 cluster file 給 haploclone（base 模式 `-c`）建樹，讓重建快很多、準確度不輸 A1 全程取樣。
  起點（11-20 基準，20 棵 3-clone 樹，depth 60，purity 1）：完整重建（clone 數＋樹形都對，兩個 seed 都對）base 2/20、A1 9/20；A1 單次 run 中位數約 11 分鐘。
  haploclone 的 HP 模式（a1/a2）不接受 cluster file（`haploclone/src/main.rs:444`），所以 HP 資訊只能在預先分群這一步用上。
- 次目標（使用者 2026-12-08）：讓 diplosim 模擬出的樹與 bulk 資料更像真實腫瘤（逼真度）。
- 評估單位：一棵 diplosim 模擬樹。

## 三條線
- 主線：HP 預先分群工具。每個 SNV 在自己那條 HP 的 VAF（1+1、purity 1 時期望值＝CCF）比總 VAF 多一倍解析度；用 binomial mixture＋BIC 選群數，輸出 cluster file，再跑 haploclone base `-c`。比 clone 數、完整重建、時間。
- 第二線：diplosim 逼真度。12-07 `vaf_reachability` 用各株自己的參數仍判「不像」（HG008 KS 0.105、HCC1395 0.155）；先找出是哪幾個 VAF 區間差最多、由哪個機制造成。
- 探索線（對比探勘）：A1 成功的樹 vs 兩模式都失敗的樹，回到原始計數（每個 SNV 的 HP1/HP2 alt/ref）逐項量差異，看失敗是資料本身不可分，還是模型沒用到某個訊號。
- 上一輪「大膽但沒做」：無（第一次執行）。
- 使用者給的方向：模擬器同時模擬真實演化樹與 bulk 定序資料；做 HP 專屬的 long read SNV 預先分群預處理工具，因為 haploclone 建樹太慢、相關實驗太慢。
- 新機制試探：每 3 小時至少 1 個。

## 資源
- 同時程序上限：haploclone `--jobs 24`（伺服器 112 核、多人共用，開場時負載約 15）。一批 20 棵 × base/A1 × 2 seed＝80 次 run 約 1 小時（12-06 計時）；單次 run 中位數約 11 分鐘、最慢約 40 分鐘。
- 記憶體：503 GB，單次 run 遠小於此，不是限制。
- 磁碟上限（新產物總量）：100 GB（/bip8_disk 剩 1.9 TB）。11-20 基準 80 次 run 含 trace 約 5.8 GB。刪除指令被權限擋下，trace 不能事後刪，所以新 run 只存必要輸出。

## 規則
### 這次放寬的階段性限制
- CLAUDE.md 已在 2026-12-08 精簡，haploclone 新實驗暫停已解除（使用者 2026-12-08）。

### 硬限制（不放寬）
- 不 push、不合併；main_work commit 只在 branch `autoexp/20261208`。
- haploclone 有未 commit 的修改（使用者要求原樣不動）：要改 haploclone 時用 `git worktree` 另開目錄與 branch `autoexp/20261208`，新做法用旗標或環境變數切換，不改預設路徑的輸出（`cargo test --release` 的 golden 測試要過）。
- 不 commit 論文全文、PDF、金鑰、個人資料。
- 輸入資料唯讀：`/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work/in*`。
- 不刪檔（權限設定擋下）。

## 回溯
- 起點：tag `autoexp-start-20261208`；這段期間的 commit 都在 branch `autoexp/20261208`，主線不動。
