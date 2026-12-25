# autoexp 20261224

使用者授權（2026-12-24 21:49 下 `/autoexp`，當晚 22 點左右回覆四個問題）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-25 13:00**。

## 目標
- 單一 bulk long read 樣本，把 SNV 分成 clone 群：**群數分對的樹要到 95%**；沒分對的樹，**群數最多差一群**。重點是 CCF 相近（差 < 0.10）的 clone 常被併成一群。
- 起點是目前最新的「HP＋read pair 聯合分群」與「聯合排樹」；可以改它們、組合別的特徵，或從原始資料取出還沒用過的資訊。
- 達不到 95% 時，要說清楚差在哪裡：是方法沒用到證據，還是資料裡沒有證據；以及要多少、哪一種資料才到得了。
- 使用者選的兩段目標：先在 40× 做到最好並量出上限；再找哪種資料組合（加深、更長 read、甲基化等）能到 95%；兩段都要求最多差一群。
- 評估單位：一棵模擬樹的一次 read 抽樣（混合 3、4、5 個 clone 與不同參數）。整棵樹的樹形完全一致是觀察指標，SNV 混群不計。

## 資料摘要（會放進 subagent 的提示：有哪些資料、路徑、欄位；不寫做法與結果）
- **模擬（有真值）**：diplosim（Rust，`/bip8_disk/boyu114/main_work/diplosim/`，`--help` 看參數）。一棵樹有 clone 樹、每個 clone 的 CCF、每個 SNV 屬於哪個 clone。轉檔後每棵樹一個 `in/` 資料夾：
  - `data_hp.tsv`：每個 SNV 的 `ref_counts alt_counts major_cn minor_cn tumour_content snv_hp cn_hp1 cn_hp2 ref_hp1 alt_hp1 ref_hp2 alt_hp2 ref_unphased alt_unphased segment_id`
  - `pairs.tsv`：同一條 read 蓋到的兩個 SNV：`mutation_i mutation_j hap n11 n10 n01 n00`（11＝兩個都有突變）
  - `segments.tsv`：片段的拷貝數狀態與比例；`truth.tsv`、`truth_tree.tsv`：真值，只能用來評分
  - 看格式可開 `/bip8_disk/boyu114/autoexp_runs/data/clone5_diag_20261224/` 裡任一棵（5 個 clone，已看過的樹）
  - 常用條件：1000 個 SNV、每 Mb 5 個、40×、read 20 kb、purity 1 或 0.6、拷貝數 1+1、主幹佔一半 SNV；沒有讀錯、沒有假 SNV
- **真實原始 read（唯讀）**：HCC1395 ONT 5 kHz tumor BAM，有 HP 標記與 5mC／5hmC 甲基化（MM／ML）標籤：`/bip8_disk/boyu114/longphase-s-origin/output/hcc1395_old_tagging_rerun/hcc1395_old_tagging.bam`（283 GB，HP 值 1、2、1-1、2-1、3）；HCC1395 ONT 另一批，純度 5 種，沒有甲基化標籤：`/big8_disk/boyu114/hcc1395_hp_split/tagged_t{10_n40,20_n30,30_n20,40_n10,50_n00}.cram`（參考序列 `/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta`）。HCC1395 拷貝數很複雜，1+1 區很少
- **真實資料的結果表（唯讀）**：HG008 的 bulk 體細胞 VCF（ONT、HiFi）、8 株選殖株 VCF、119 顆單細胞 VCF：`/big8_disk/boyu114/benchmark_data/GIAB/HG008/`（單細胞和選殖株只能當驗證）；HG008 的 haploclone 輸入表：`/bip8_disk/boyu114/hg008_haploclone/input`、`/bip8_disk/boyu114/hg008_haploclone_pacbio/input`；8 株癌細胞株逐突變單倍型 `/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/`；CASTLE 拷貝數 `/big8_disk/boyu114/benchmark_data/CASTLE/`；ASCAT 結果 `/big8_disk/boyu114/hcc1395_ascat_5khz/`
- 工具：haploclone（Rust，`/bip8_disk/boyu114/haploclone/`，worktree 在 `/bip8_disk/boyu114/autoexp_runs/src/`）

## 現有做法（一句話；外圈 subagent 的提示用）
每個 SNV 在自己 HP 上的突變 read 數，加上同一條 read 蓋到的兩個 SNV 的 11／10／01／00 條數，放進同一個似然（群中心＝CCF、群之間有樹與 sum rule），從 1 群開始一次加一群，用參數式 bootstrap 檢定要不要加；分完群再用同樣的證據排樹。

## 主流做法（開場 5 個獨立 subagent 提案的分群；最大一群 = 第一份禁用清單）
- **最大一群（3／5）＝第一份禁用清單：同一條 read 上的 5mC 甲基化當額外的 clone 標記，和 SNV 配對後放進聯合分群**（提案 1、4、5）。三個都提到從記憶索引看過「甲基化沒幫助」的舊結論，不算完全盲測。各自的小測：
  - 提案 1：HCC1395 單拷貝區 221 個 SNV，77 個（35%）旁邊 ± 10 kb 有甲基化差 ≥ 0.8 的 CpG；打亂標籤約 0.01 個／SNV。估每個 SNV 要 0.07 個以上才夠
  - 提案 4：267 個獨立位點有 20 個旁邊有強分離區間（打亂期望 0.12），約 4 個／Mb；標記是用 SNV 標籤找的，約 6 個靠近著絲點
  - 提案 5：169 個 SNV 有 79% 的 alt 與 ref read 甲基化不同；只比了 alt 和 ref，沒證明能分開相近的父子群
  - 共同弱點：都用 SNV 標籤去找標記。探勘那份不看標籤，雙峰位點只有約 0.6 個／Mb
- 1／5：對樹、CCF、群大小積分，用後驗決定群數（提案 2；和本次主線同樣的做法。子代理說它的環境帶有專案記憶、也看過 clone5 診斷的程式，所以不算完全獨立）
  - 子代理自己的模擬（purity 1，先驗限定 3–5 群）：40× 102 棵對 63（62%），自報機率也是 62%；同 30 棵 160× 對 21、160×＋100 kb 對 24（自報 82%）；SNV 密度加倍 30 棵對 18
  - 先驗放寬到 2–7 群，102 棵只對 48；只換判定規則（41 棵）21 → 22，沒有用。數字是子代理說法，沒有重算
- 1／5：把全基因組的 SNV 都放進來、非 1+1 區加拷貝數模型（提案 3；估 1000 → 15000 個 SNV 時有證據的樹 52% → 82%，再加 100 kb read 到 95%）。需要 1 Gb 以上的模擬，使用者說過不要，先不做

## 已知背景（開場讀知識庫；每條附來源路徑）
- 已知結論（沿用）：
  - 現況：獨立驗證 250 棵（5 組參數）群數對 178–179，錯的幾乎都少一群；差兩群的只有 2 棵（`lab_report/haploclone_reconstruction/2026-12-23_validation_sets/`，`score_rows.txt` 的 `now`）
  - 5 個 clone：100 棵只有 18 棵剛好 5 群；少分的 70 棵裡搜尋失敗 0、弱證據 16、沒證據 54。無雜訊下深度最有效（40× 18 → 160× 51），SNV 加倍沒用，80×＋50 kb＋2000 SNV 也只到 56（`…/2026-12-24_clone5_undersplit/`）
  - 分得開的條件：貼主幹靠「主幹在自己 HP 上沒有 ref read」；兄弟靠 10／01 read；同一條線的父子只能靠 10 read，≥ 2 條才分得開（`…/2026-12-20_close_ccf/`、memory `parent-child-ten-reads`）
  - 子 clone 自己的 30 Mb 拷貝丟失可以分開相近的父子（無雜訊 11 → 27／30）與兄弟（`…/2026-12-22_loh_length_clean/`、`2026-12-23_cnloh_clean/`、`2026-12-23_sibling_loh_clean/`）
- 重新檢驗：「資料沒有證據」是用目前模型的似然與 1% 門檻判的，沒有量過「知道真正參數分布時，任何方法最多能對幾棵」。
- 文獻裡現成的方法：PyClone-VI＋PhyClone 當外部基線（預設 prior；`…/2026-12-23_validation_sets/`）。讀數層級甲基化當支系標記只試過「每個 SNV 的平均甲基化」，沒試過「同一條 HP 上 read 分成兩種甲基化狀態的位點」當新標記（`autoexp/20261212/REVIEW.md`、`autoexp/20261213b/REVIEW.md`）。
- 先前測過、這次不重做：VAF 混合的搜尋與門檻微調、signature、假 SNV 過濾、read 末端過濾（使用者決定先不開雜訊）。

## 開場探勘（`gate scout`；抽到與自選的來源各一列）
| 來源 | 以前用過幾次 | 看到什麼（數字、檔案） | 意外嗎 | 可以試什麼 |
|---|---|---|---|---|
| HCC1395 ONT BAM（重算） | 0 | 一個流通槽放了兩次：小區 2792 條主要紀錄裡 416 個 read 名稱出現兩次 | 是（S5） | 用之前先依 read 名稱去重 |
| PRCGAP H209 | 0 | 單拷貝區 VAF 0.6–0.9：另一條 HP 還在 7.8%，已丟失 0.6% | 是（S6） | 先用只剩一條 HP 的區域決定群數 |
| PRCGAP H1437 | 0 | 27.3% 片段是子群拷貝數；chr6、chr21 的 hap2 都約 0.39 份 | 是（S7） | 非整數拷貝數當 CCF 錨點 |
| HG008 HP 繼承（11-23） | 0 | 分支 143 個 SNV 只有 1 個 HP 不一致，主幹 2195 個有 45 個 | 否 | 不一致的先排除再分群 |
| HG008 8 株完整樹（11-26） | 0 | 每株自己的 SNV 225–792 個，內部節點常只有 19、22、31 個 | 是（S8） | 模擬加內部小群的樹 |
| M16 fastppm | 0 | 作者說沒有對頻率積分求邊際似然 | 否 | 這正是主線的做法 |
| T67 肝癌多區 | 0 | 13 個腫瘤 235 區，訊號來自空間 | 否 | 無 |
| 調查：truncal 比例 | 0 | 引用的 224 (20%) 可能是 L1 事件 | 否 | 更正前不引用 |
| 調查：獨立證據 | 0 | HG008 有兩組相近的非主幹群（0.39–0.45 對 0.40；0.13 對 0.13） | 否 | HG008 bulk read 當真實驗證 |

## 三條線（並行；外圈可以調整或寫理由推翻）
- 主線：把聯合分群與聯合排樹接成一個模型，讓所有證據一起決定群數（含同一條 read 上 3 個以上的 SNV、10／01 不同群規則、排樹結果回頭修正分群、群數的決定方式）。先量「知道真正參數分布時最多對幾棵」，看方法還差多少。
- 第二線：現有原始資料的組合各值多少（深度、read 長度、SNV 密度、子群拷貝丟失、混合平台），找出群數對 95% 與最多差一群各需要什麼資料。
- 探索線（三道，各自至少做到一次試探；題目連回上面的開場探勘）：
  - 沒用過的資料：甲基化標籤當 read 標記（S9）。先量「不看 SNV 標籤也找得到」的標記密度，再決定模擬要放幾個
  - 論文裡沒試過的做法：M16 作者自己寫沒做的「對頻率積分的邊際似然」（主線在做）；探索線改試非整數拷貝數當 CCF 錨點（S7）
  - 舊實驗沒解釋的結果：SNV 加倍時 read pair 也加倍，群數卻沒有變好（18 → 21／100），和「父子靠 10 read 數」的說法不合
- 跨次點子（`gate ideas`）的處理：I2（密集配對的近似解）排入主線、I6（偵測下限）排入第二線；其餘已由 gate 記下
- 使用者給的方向：探索聯合分群＋聯合排樹的更多組合，以及兩個資料夾裡的原始資料；同意的新輸入：甲基化、同樣本 short read（只在模擬）、小型 indel 與 SV

- 評估資料（開跑時定稿）：`dev.pe4`＝300 棵模擬樹，給方法的 purity 帶標準差 0.04 的誤差；保留組 `hold1.pe4`、`hold2.pe4`、`hold3.pe4`。程式與資料在 `/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/`
## 資源
- 同時上限：約 100 個執行緒（112 核，別人平常用約 15–30）；haploclone 每個程式約 3–4 個執行緒，所以同時最多約 28 個，bayes 每個 1 個執行緒；單棵分群＋排樹約 2–170 秒、記憶體 < 8 GB
- 磁碟上限（新產物總量）：20 GB，放 `/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/`（`/bip8_disk` 剩 1.2 TB；`/big8_disk` 只剩 292 GB，不寫入）
- 其他：共用伺服器，每核負載超過 1.5 就不再開新工作

## 規則
### 這次放寬的階段性限制
- haploclone 可以改：開新 branch、選項預設關（使用者 2026-12-11、12-24 記錄的長期決定）
- 方法輸入可以加：甲基化、同樣本 short read（只在模擬，不下載）、小型 indel 與 SV（使用者 2026-12-24 回覆）
- 未 commit 的 `report/ICONS.md`、`report/icons.py`、`report/2026_12_30_slides/` 原樣留著，不改也不放進任何 commit（使用者 2026-12-24 回覆）

### 硬限制（不放寬）
- 方法的輸入只用單一 bulk 樣本的 read；單細胞與選殖株只能當驗證，不能當輸入
- 只讀 `/bip8_disk/boyu114/`、`/big8_disk/boyu114/`，以及使用者另外同意的 `/big8_disk/yungjen114/data/HG008/`（ONT／HiFi read）；原始資料唯讀，不下載大型公開資料
- 模擬不開假 SNV、讀錯、HP 錯標（使用者 2026-12-22），結果當上限報
- 評估只看群數與樹形，和真值完全相同才算對；真值檔只能用來評分
- `validation_20261223` 是凍結的驗證資料，不拿來調方法；看過的樹不當保留組
- 不 push、不發布、不合併回主線、不刪檔

## 回溯
- 起點：tag `autoexp-start-20261224`；這段期間的 commit 都在 branch `autoexp/20261224`，主線不動
- 12-25 02:15：D4（每棵 2000 個 SNV、300×）單一工作的記憶體上限從 16 GB 提高到 80 GB（44 棵同時算，每棵約 1–2 GB；機器還有約 230 GB 可用）；E2-A02 用約 75 GB，跑完就釋放
- 12-25 03:35：磁碟上限從 20 GB 提高到 35 GB。現在 21.5 GB，其中 `tmp/` 6.9 GB 是產生資料時留下的暫存（不能自己刪，列進 REVIEW 給使用者刪）；`/bip8_disk` 還有 1.2 TB。D5 的記憶體上限同 D4，80 GB
