# autoexp 20261209

使用者授權（2026-12-09 15:30）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-10 08:00**。

## 目標
- (A) haploclone 預先分群在 **subclonal 拷貝數**下不再大量多切（上一輪未解的意外 #9），同時不壞掉 clonal CNA 與 1+1 的結果；順帶回答使用者的問題：拷貝數維持整數時，轉檔用 floor（現行 `int()`）還是 ceil。
- (B) 真實資料的位點過度離散 ρ：**autoexp 先自己從腫瘤資料估**（不靠外部值）；沒效才用論文建議的 germline 雜合位點 HP 比（上一輪已量好：HG008 ρ 0.0086–0.0109）。
- (C) TRACERx 5 clone 樹比 diplosim 淺：找出原因（框架、移植、還是多區域重建造成）。
- 評估單位：一棵模擬樹（subclonal CNA 組、clonal CNA 護欄組、1+1 組）；真實資料 HG008、HCC1395（無真值，分開報告）；TRACERx 真實樹 401 棵與作者模擬樹 500 棵。

## 已知背景（開場讀知識庫；每條附來源路徑）
- 已知結論：
  - diplosim 的 CN_A／CN_B 是所有腫瘤細胞的平均拷貝數，subclonal CNA 時是小數；這組模擬 49% 的 SNV 帶小數 CN（開場 EDA）。截斷 `int()` 是多切主因之一：3 clone 3/20 → 四捨五入 9/20；小數擬合 c≈1 3 clone 17/20 但 5 clone 1/20；m 邊際 Python 原型 15/20、4/20 但 HCC1395 類護欄 15 → 11（`autoexp/20261208b/LOG.md` 嘗試 42–47）。**沿用**，不重跑。
  - 多出來的群沒有偏向 subclonal CN 區（假群 55% vs 真群 51%，嘗試 45 前的診斷 `LOG.md:571`）。這和文獻「CN 假群集中在 CN 區段」的規則（CONIPHER）衝突 → **要重新檢驗**：可能是因為 49% 的 SNV 都在 subclonal 區，比例差異本來就小。
  - 自動估 ρ（最大群的離散度）在 HG008／HCC1395 不夠，主幹被切成兩群；外部 ρ 0.009–0.011 才合成一群（`autoexp/20261208b/REVIEW.md`、嘗試 29–31）。**沿用**。
  - TRACERx 5 clone 樹比 diplosim 淺，不是抽樣誤差（p < 0.001）；`--topology recursive` 只修好 5 clone 深度、6／7 clone 變差（嘗試 11、12）。**沿用**。
- 文獻裡現成的方法（`research/literature/surveys/phyclone_connected_2026-12-09/summary.md`）：
  - subclonal CN：CONIPHER 併回 CN 假群（M39）、CNAqc 期望峰（M23）、DeCiFer 同時選群與基因型（M19）、DETOPT 受 CNA 影響的 SNV 只放進既有群（M20）、CONET／ALPACA 把 CN 事件掛到樹的邊（M37、M27）。
  - ρ：每群各自 ρ（SigTracer M33）、固定樹後 profile likelihood（fastppm M16）、germline 雜合位點（DeCiFer M19、THEMIS M41）。
  - TRACERx：作者用同一框架模擬的 500 棵樹在本機（M40），可直接比深度。
- 先前測過的結果：見上；分數基線都在 `autoexp/20261208b/LOG.md`。

## 三條線（並行；外圈可以調整或寫理由推翻）
- 主線（A）：subclonal 拷貝數。先做 floor／ceil／round 對照（使用者要的），再打多切：候選順序 (1) 受 CN 影響的 SNV 不參與選群數、只分派到既有群（DETOPT／上一輪嘗試 43 的改良：不是排除，而是在 K 選定後再分派並允許 m＝0..c）；(2) CN 假群併回規則（CONIPHER，先重驗它的前提）；(3) Rust 版 m 邊際 EM（上一輪大膽點子）。
- 第二線（B）：ρ 自己估。陽性對照用上一輪的雜訊模擬（alt ~ BetaBinomial(depth, 真值 CCF, ρ)，`autoexp_20261208b_data/noisy2`），再加 ρ 掃描 0.003／0.01／0.02。候選：選群數與 ρ 一起估（每個 K 用 profile likelihood 估 ρ，再做 bootstrap LRT）；每群 ρ。放棄條件達到 → 換 germline 雜合位點（論文建議）並在 REVIEW 說明。
- 探索線（C）：TRACERx 淺樹的對比探勘：真實樹 vs 作者模擬樹（同框架）vs diplosim，同一深度定義、同 clone 數分層比較；差在哪一步（拓樸產生、剪葉、clone 偵測下限、多區域合併）。
- 上一輪「大膽但沒做」的處理：
  - Rust 版 m 邊際 EM → 主線候選 (3)。
  - 樹約束的混合模型（sum rule 綁參數）→ 不做：需要先解決選群數與 CN，留給之後。
  - AU／RELL 樹形支持度 → 不做：和這輪三個目標無關。
  - 共現的 SNV 層級分群（不靠 MCMC）→ 不做：上一輪顯示預先分群已和 A1＋C4 一樣好。
  - HG008 共現逐 read 用 HiFi／單細胞核對 → 不做：單細胞 VCF「沒 call ≠ 沒有」未解，需新資料。
- 使用者給的方向：ρ 先自己試、沒效再照論文；拷貝數維持整數（有差就比 floor 與 ceil）；TRACERx 淺樹交給 autoexp（12-09）。
- 新機制試探：每 3 小時至少 1 個。

## 資源
- 同時程序上限：40（伺服器 112 核、多人共用，開場負載約 17）。
- 計算量：Rust 預先分群每棵樹約 8 秒（16 執行緒）；diplosim 一棵 < 0.1 秒；TRACERx 表格計算秒級。記憶體不是限制。
- 磁碟上限（新產物總量）：30 GB；資料放 `/bip8_disk/boyu114/autoexp_20261209_data/`，trace 放 `run_*/<子目錄>/`（已 gitignore）。

## 規則
### 這次放寬的階段性限制
- 無（專案規則 12-08、12-09 已放寬：short read 可當驗證參考、diplosim 可模擬雜訊、參數不固定）。

### 硬限制（不放寬）
- 不 push、不合併；main_work commit 只在 branch `autoexp/20261209`；haploclone、diplosim 的改動各開新 branch（haploclone 用 worktree `/bip8_disk/boyu114/haploclone_precluster`；原目錄 `exp/float-variants` 的未 commit 修改不動）。
- 拷貝數輸入維持整數（使用者 12-09）；haploclone、diplosim 預設輸出要改時用旗標切換，並跑 `cargo test --release`。
- 不 commit 論文全文、PDF、金鑰、個人資料；輸入資料唯讀；不刪檔（權限擋下）。
- 執行中的 job 用凍結的 binary 副本（`autoexp_20261209_data/bin/`），不在 job 跑時重編。
- numpy 腳本不加 `python3 -I`。

## 回溯
- 起點：tag `autoexp-start-20261209`；這段期間的 commit 都在 branch `autoexp/20261209`，主線不動。
