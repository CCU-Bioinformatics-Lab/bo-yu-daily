# autoexp 20261213

使用者授權（2026-12-13 12:51）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-13 17:00**。目標照提案；已追蹤的未 commit 檔案全部 commit（ef30eabf）。

## 目標
- **問題：** 1+1、只有 SNV 的單一 bulk 樣本，加入真實的讀數雜訊（caller 的假 SNV、HP 錯標）後，long read 的 HP 資訊能不能讓重建比「只看總讀數」更好？好多少？（使用者 12-13 決定：雜訊模型進 diplosim，這輪做 HP 過濾。）
- 評估單位：一棵模擬樹（diplosim seed）。群數混合 3／4／5 clone（memory `eval-mixed-k-holdouts`）。
- 主指標：整棵樹全對；並列使用者的相容集合評分（群數對＋真值樹形在加總規則相容集合內，memory `scoring-compatible-set`）。假 SNV 自成的 clone 算多出來的 clone（`score_noise.py`）。

## 階段
1. **校準（第二線第 1 步）**：用真實資料的假 SNV（caller PASS 但不在真值）量三件事：每個真 SNV 對應幾個假 SNV、假 SNV 的 VAF 分布、alt 在兩條 HP／單一 HP 的比例；另量 HP 錯標。完成條件：至少 HG008 一組數字（附來源）寫進 PROTOCOL 追加，並決定 diplosim 雜訊（新 branch、預設關）怎麼依此產生。之前用 diplosim 暫定值 `--noise-profile ont` 只做試探，不下結論。
2. **比較**：在校準後的雜訊下，比 HP 做法與只看總讀數的做法（主線）。

## 主流做法（開場 5 個獨立 subagent，`iid/REPORT.md`）
- 5／5 同一群：**HP 一致性似然比（真：alt 只在一條 HP＋錯標；假：alt 依深度分到兩條 HP）換成每個 SNV 的 PhyClone 離群先驗**，軟性、不硬刪。共同風險：alt 2–3 條時鑑別力弱；只在單一 HP 的系統性假 SNV 分不出。
- → 第一份禁用清單（探索線與第一次外圈）：1. HP 一致性似然比當離群先驗（含硬過濾、加權等行為等價的變體）。

## 已知背景（附來源；標明沿用、重新檢驗或不管）
- **無雜訊 1+1 下，HP 的 CCF 資訊不比總讀數多；配對是唯一額外資訊**（`autoexp/20261212b/REVIEW.md` 結果 5）。**沿用**：所以這輪 HP 的價值只可能來自雜訊。
- **SNV HP 上的 ref 不是雜訊**（使用者 12-13 糾正；memory `hp-ref-reads-not-noise`）：ref 來自沒帶 SNV 的細胞，diplosim 已畫出。**沿用**：不模擬「ref 漏入」。
- **HP 錯標**：真實 ONT 5 株 0.15–0.26%、HG008 0.95%（`lab_report/sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/README.md`）；12-10 消融錯標單開讓主幹切開 0→9（`lab_report/sim_vs_real/2026-12-10b_noise_ablation/README.md`）。**沿用**數值，HG008 另當高錯標情境。
- **開場 EDA：真實假 SNV 差很多**（`eda/clairs_fp.txt`、`eda/hg008_fp.txt`）：
  - Google 5 株（ClairS T/N vs orthogonal-tools benchmark，benchmark 區內）：假／真 0.02–6%，假 SNV 中位 VAF 0.3–1.0（多是 VAF≈1），**VAF < 0.2 的假 SNV 只有真 SNV 的 0.00–0.03%**。注意：這個 benchmark 可能含同類 long-read caller（循環），會低估。
  - HG008（NIST v0.4，benchmark 區內）：ClairS T/N 假／真 0.29，VAF < 0.2 的假 SNV = 真的 4.6%；**ClairS-TO（tumor-only）假／真 2.16**（中位 VAF 0.56，像生殖系漏網），VAF < 0.2 = 12.6%。
  - **ClairS-TO 已有 `MultiHap` 過濾**（alt 跨單倍型就標掉；HG008 benchmark 區內 3239 個）→ 真實流程裡 caller 已經做了一次 HP 過濾。**重新檢驗**：HP 在 caller 之後還剩多少可做。
- **pilot（`eda/pilot.sh`，20 棵 3 clone，暫定 `ont`）**：整棵全對 12 → 8／20；假 SNV 自成 clone 9 次；1000 個假 SNV 全進了 clone；**離群模型 `-l 0.01` 完全沒作用**（和不開逐棵相同），可能是預先分群後離群只能整群判。**這次要處理**（主線第 1 步）。
- 現成方法：PhyClone 的離群模型（`-l`、`--assign-loss-prob`）；caller 端的 HP 過濾（ClairS-TO MultiHap）。知識庫沒有「重建端用 HP 濾假 SNV」的紀錄（`research/findings.md` 無）。

## 三條線（並行；外圈可以調整或寫理由推翻）
- **主線：HP 做法 vs 只看總讀數**
  1. 先讓離群模型真的能作用（預先分群後離群被吃掉的原因；haploclone 新 branch、預設關）。
  2. 比較組（同一批樹、配對）：(a) 不處理；(b) 只看總讀數：均一離群先驗、依 alt 數／VAF 的凍結規則過濾（規則一次定好，memory `no-threshold-iteration`）；(c) HP 硬過濾（alt 兩條 HP 都有且超過錯標期望）；(d) 主流做法：HP 一致性似然比 → 每 SNV 離群先驗；(e) 真值過濾（上限）。
  3. 依 alt 數分層報增益，回答「增益從哪裡來」。
- **第二線：雜訊校準（階段 1）**
  1. HG008 的假 SNV（ClairS T/N、ClairS-TO）上量每條 HP 的 ref／alt（沿用 `autoexp/20261210/bulk/worker.py` 的 HP 規則；HG008 用它自己的 reference 與分相），得到 alt 在兩條 HP 的比例、VAF、假／真比例；Google 5 株當低雜訊對照。
  2. diplosim 依此產生假 SNV（新 branch、預設關）；優先「從真實逐位點表抽樣」（使用者 12-10 的方向 `--noise-from`），比參數化簡單時才用參數。
  3. 兩個情境：有正常樣本（T/N）與 tumor-only（含生殖系漏網，VAF≈0.5、alt 在單一 HP；purity < 1 時才和主幹分得開）。
- **探索線（對比探勘）：** HG008 真實資料上，**低 VAF 的假 SNV vs 同 VAF 的真 SNV**，回到原始 read 量 HP 以外的差異（股向、鹼基品質、read 上的位置、MAPQ、離最近雜合位點的距離、alt read 的甲基化、read 長度），看有沒有 HP 抓不到的訊號；同時看 diplosim 的假 SNV 和真的像不像。禁用清單：主流做法。
- **上一輪「大膽但沒做」的處理：**
  - 分相 subclone 拷貝數事件當先後標記 → 不做：這輪是 1+1（使用者定的範圍）。
  - 讀錯＋HP 過濾 → 就是這輪的主線。
  - 從頭重做方法的 5 clone 版 → 不做：使用者 12-13 決定不移植 ours。
- **使用者給的方向：** 雜訊模型進 diplosim，這輪做 HP 過濾（12-13）。
- **新機制試探：** 每 3 小時至少 1 個。

## 資源
- 同時程序上限 50（112 核；開場時負載約 9）；`*_NUM_THREADS=1`。haploclone 一棵樹（1000 SNV、-b 1000 -n 3000、4 chains）約 10 秒（pilot 80 個 run 47 秒，平行 20）。
- 真實資料：HG008 pileup 一株一條染色體約數分鐘（上輪 worker.py，12 平行）。
- 磁碟上限 30 GB；資料放 `/bip8_disk/boyu114/autoexp_20261213_data/`。
- bin（凍結，`<資料夾>/bin/`）：diplosim main `d3e4d2c`（md5 c62f6ee9）、haploclone main `4f85f67`（df081303）。

## 規則
### 這次放寬的階段性限制
- 無。

### 硬限制（不放寬）
- 專案 CLAUDE.md：不 commit 論文全文、金鑰、個資；不 push、不合併回主線。
- diplosim、haploclone 的改動在新 branch（worktree 放在資料夾的 `src/`），預設關、預設輸出逐位元不變。
- 真實資料唯讀（HG008 共用副本、Google 細胞株、caller 輸出）。

## 回溯
- 起點：tag `autoexp-start-20261213`；這段期間的 commit 都在 branch `autoexp/20261213`，主線不動
- **13:10 追加**：兩個 haploclone 佇列同時跑（各 40 平行）讓負載到 744（每個 haploclone 約 2 核、最多 17 執行緒）→ 停掉 base_tn，之後 haploclone 一次只跑一個佇列、平行 ≤ 25（約 50 核）。
