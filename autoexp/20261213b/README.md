# autoexp 20261213b

使用者授權（2026-12-13 19:26）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-14 13:00**。目標照提案；diplosim、haploclone 開新 branch 加功能（預設關、不合併）已授權；已追蹤的未 commit 投影片檔先 commit（0d4075d9）。

## 目標
- **問題（使用者 2026-12-13）：** 1+1、只有 SNV 的重建不要放棄。目前只用了 HP 與讀數配對（第十頁「到達資料上限」太突然）。試三個 long read 特徵能不能讓重建更好：(1) 一條 read 蓋到 ≥ 3 個 SNV 的 read 單倍型、(2) 甲基化當 clone 標記（重點：當祖先約束，解決兄弟被排成父子）、(3) SV 與拷貝數斷點當 clone 標記（SV–SNV 同讀數連結）。
- 評估單位：一棵模擬樹（diplosim seed）。保留組混合 3／4／5 clone（memory `eval-mixed-k-holdouts`）。
- 主指標：整棵樹全對（3 個 haploclone seed 多數決）；並列相容集合評分（memory `scoring-compatible-set`）、群數對、一對一。
- 基線：HP 預先分群＋讀數配對（haploclone main），固定 50 棵上 25／50 全對（20261212b，seed 1／4／5 多數決）；失敗 13 分群＋12 排樹（10 棵兄弟被排成父子）。

## 主流做法（開場 5 個獨立 subagent，`iid/REPORT.md`）
- **5／5 同一群：每個 clone 一個沿樹繼承的甲基化平移 δ；某 clone 的 SNV，alt read 來自子樹細胞、同 HP ref read 來自子樹外細胞 → 兩個平均都是 δ 的 CCF 加權混合；線性高斯、積掉 δ，加進樹似然。** 主要宣稱解排樹（兄弟 vs 父子預測的 alt／ref 對比不同），分群較弱。共同關卡：先在 HG008 確認平移真的依 clone 不同；共同風險：平移不是 clone 專屬 → 模擬循環。
- 4／5 主動排除 (1) ≥ 3 SNV read 與 (3) SV／斷點，理由是太稀。
- → 第一份禁用清單（探索線與第一次外圈）：1. 甲基化 clone 平移的混合似然（含硬門檻、加權等行為等價的變體）。

## 已知背景（附來源；標明沿用、重新檢驗或不管）
- **VAF 資訊上限**：真參數逐 SNV 指派一對一 37／50；分群失敗的 13 棵給真值分群就救回（`lab_report/haploclone_reconstruction/2026-12-12g_1plus1_failures/`）。**沿用**：分群只有新資訊來源能救。
- **排樹**：20 kb、每 Mb 5 個 SNV 時約三分之一的樹樹形後驗各半，兄弟間沒有配對（同上）；haploclone 打平時偏直線（log_p_one 減 Σ ln(children!)，20261212b 後續）。**沿用**。
- **HG008 甲基化**（`autoexp/20261212/REVIEW.md` 結果 3）：alt read 的 5mC 比同位點同 HP ref read 高，E 支 PacBio +0.031、ONT +0.048；平移在 D 支出現、E 繼承，**主幹與 A、B 為 0**（約 5 條邊只有 1 條有平移）；VAF 接近的兩對分不開（AUC 0.48–0.52）；全 read 混合估不出比例。模擬加進分群（每 SNV 統計量、外部 `addmeth.py`）：4:0、p ≈ 0.13，且全來自「兄弟各自有平移」的假設 → 不採用。**這次重新檢驗**：改用在排樹（祖先約束），模擬的「哪些邊有平移」依 HG008（約 1／5 條邊）掃描，不假設每條邊都有。
- **SV**（`autoexp/20261211c/REVIEW.md`）：SV 當點標記 = 多幾個 SNV；斷點 CCF 認事件 clone 71%。diplosim branch `sv-20261211c`（`--n-sv`，已輸出 `_sv_pairs.tsv` SV–SNV 同讀數）、`sv-cn-20261211c`（`--sv-cn-events`），都沒合併。**這次要做**：SV–SNV 連結用在排樹與分群；SV 數照真實。
- **配對**：讀長 100 kb、每 Mb 25 個時真值分群 48／50；M4／M9（配對進逐 SNV 指派）已在 haploclone main（預設關）。HG008 每 Mb 約 5.3 個 SNV、等效約 37 kb（`research/findings.md` Q 讀長）。
- **開場 EDA（`eda/multi_*.txt`，NIST v0.4 benchmark 9,810 個 SNV）**：ONT read 中位 36 kb；**SNV–read 出現次數有 24% 在蓋到 ≥ 2 個 SNV 的 read、6.5% 在 ≥ 3 個**（PacBio 中位 18 kb：18%、4.6%）；**ONT 超長（UL）中位 111 kb：48%、21%**。若 SNV 均勻（λ ≈ 0.19），≥ 3 只約 1.6% → **真實 SNV 成簇，多 SNV read 約是均勻的 4 倍**；diplosim 位置均勻。**這次要處理**（探索線）。
- 現成方法：PhyClone 樹似然＋配對項（haploclone）；甲基化譜系追蹤文獻（fluctuating CpG 等）待查。

## 三條線（並行；外圈可以調整或寫理由推翻）
- **主線：甲基化當祖先約束（使用者方向 2；也是主流做法）**
  1. 關卡（真實）：HG008 上用 8 株參考樹的分枝標籤，量每個分枝 SNV 的 alt 對同 HP ref 甲基化差，確認哪些邊有平移、量級多少，給模擬當校準（只校準實測過的量；「兄弟各自有平移」只當假設掃描）。
  2. diplosim 新 branch（預設關）：每 read 甲基化（基線、讀數雜訊 SD、每 read CpG 數），沿樹邊繼承的平移，輸出每 SNV 的 alt／同 HP ref 統計量。
  3. haploclone 新 branch（預設關）：線性高斯甲基化項，積掉 δ，加進樹似然；δ = 0 時等於原方法。
  4. 依「有平移的邊比例」與平移大小掃描，報排樹與分群各救回幾棵。
- **第二線：SV／斷點當 clone 標記（使用者方向 3）**
  1. 校準：HG008 NIST somatic SV／CNV draft 的數量與 clonal／subclonal 比例（共用副本）；文獻（PCAWG）每腫瘤 subclonal SV 數。
  2. diplosim：從 `sv-20261211c` 開新 branch，確認 SV–SNV 同讀數輸出在現行 main（drop-zero-alt）下正確；1+1 情境只放拷貝數不變的 SV（倒位、平衡易位），拷貝數改變的斷點另報。
  3. haploclone：SV 當帶讀數的標記＋SV–SNV 配對進樹似然（沿用配對項的形式）。
- **探索線（對比探勘）：真實 vs 模擬的 SNV 空間分布與多 SNV read（使用者方向 1）。** 在 HG008（ONT、ONT-UL、PacBio）與 diplosim 上量：相鄰 SNV 距離分布、每條 read 蓋到的 SNV 數、多 SNV read 連到的是同 clone 還是不同分枝（用參考樹標籤）、成簇區是真突變（kataegis 類）還是比對假象。依結果決定 diplosim 要不要加成簇位置（預設關），以及 ≥ 3 SNV 的 read 單倍型似然值不值得做。禁用清單：主流做法。
- **上一輪「大膽但沒做」的處理：**
  - 模擬成簇的假 SNV／真 SNV cis 聚集 → 真 SNV 成簇放進探索線；假 SNV 不做（這輪無雜訊，固定參數）。
  - 重建端整合 read 層假 SNV 機率、tumor-only → 不做：這輪無雜訊。
- **使用者給的方向：** 上列三個方向（12-13）；1+1、只有 SNV，固定參數（3 clone 為主、1000 SNV、purity 1.0、40×、無雜訊），保留組混合群數。
- **新機制試探：** 每 3 小時至少 1 個。

## 資源
- 同時程序上限 50（112 核）；haploclone 一次只跑一個佇列、平行 ≤ 25（20261213 負載教訓）；`*_NUM_THREADS=1`。haploclone 一棵樹（1000 SNV、8 chains）約 20 秒。
- 真實資料：HG008 一個平台全基因組 read 掃描約數分鐘（16 平行）。
- 磁碟上限 30 GB；資料放 `/bip8_disk/boyu114/autoexp_20261213b_data/`（磁碟 87% 滿，1.6 TB 空）。
- bin（凍結，`/bip8_disk/boyu114/autoexp_20261213b_data/bin/`）：diplosim main `d3e4d2c`（md5 c62f6ee9，雜訊預設關）、haploclone main `4f85f67`（df081303）。

## 規則
### 這次放寬的階段性限制
- 無。

### 硬限制（不放寬）
- 專案 CLAUDE.md：不 commit 論文全文、金鑰、個資；不 push、不合併回主線。
- diplosim、haploclone 的改動在新 branch（worktree 放在資料夾的 `src/`），預設關、預設輸出逐位元不變。
- 真實資料唯讀（HG008 共用副本、Google 細胞株、單細胞 VCF）；不重新下載。

## 回溯
- 起點：tag `autoexp-start-20261213b`；這段期間的 commit 都在 branch `autoexp/20261213b`，主線不動
