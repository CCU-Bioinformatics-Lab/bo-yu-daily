# autoexp 20261211c

使用者授權（2026-12-11 21:12）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-12 13:00**。目標照提案；haploclone `exp/float-variants` 上的未 commit 修改照使用者指示先 commit（`1f10471`），第二線另開 branch。

## 目標
- **問題**：long read 有哪些特徵，對演化樹重建的幫助比「加深定序」更大？這些特徵要能給出總讀數給不了的獨立標記或樹形約束。上一輪量到 HP 約等於多 25–50% 深度，不夠。
- 方向依使用者 12-11 晚上定的順序：
  1. 分相拷貝數的精準度；
  2. 用讀數推出事件順序，當樹形約束；
  3. SV 當 clone 標記；
  4. 甲基化。
- 使用者 12-11 晚上另外同意：haploclone 可以改預先分群。
  - 改法：片段狀態，加上 subclone 多重性限 1（只有被增加的狀態內可到 2），再加上等位拷貝數上限；HP 與總讀數兩條路徑都改。
  - 一起修改進清單 #7。
- 雜訊只用 ρ 一個參數，直接設定（haploclone 給 `--precluster-rho`）；拷貝數一律是整數（整數狀態＋比例）。
- 評估單位：一個模擬腫瘤（seed，或一份設計樹 × seed）。探索線另用 CASTLE 的 5 株細胞株。

## 已知背景（附來源；每條標明沿用、重新檢驗或不管）
- **HP 約等於多 25–50% 深度；100× 總讀數勝過 40× 加 HP**（`autoexp/20261211b/REVIEW.md` 結果 2）。**沿用**，這是這輪的對照尺：新特徵要贏過「把深度加到 1.5×」。
- **主幹加倍在 200× 可以解開，關鍵是多重性模型**（mclust8；無 HP 公平版 47／60 vs 有 HP 44／60）。深度要到約 150× 才起來；樹形全對只有 7／60（同上，結果 3、T17）。**沿用**。這輪問：更準的分相拷貝數或事件順序，能不能把門檻拉低，或把樹形補對。
- **片段狀態的誤差**：誤差 sd 0.05、漏掉 10% 時，純找到 102 vs 106；sd 0.10 時 98。這是在 E 組與 t8 保留組量的（`autoexp/20261211b/LOG.md` 19:21 T13）。**重新檢驗**：T13 的誤差是隨意設的，不分 short read 和 long read，也沒有測「等位標錯（哪一條 HP 被增加）」。這輪改用模擬的 germline 讀數去估拷貝數。
- **haploclone 的實作問題**：部分 SNV 分相時，結果反而比完全不分相差（改進清單 #7；`research/haploclone_improvements_2026-12-11.md` #6–#9）。**沿用**，第二線修。
- **subclone 加倍到 200× 仍做不到**（REVIEW 結果 4）。**這次不管**，留到有新特徵時再回來。
- **共現在嚴格標準下沒有可靠增益**（REVIEW 結果 6）。**沿用**，不再測共現分群；但事件順序線會用到共現（SNV 與 SNV、SNV 與增加片段的先後）。
- **評估要用嚴格一對一＋純找到**，群數與 tree_exact 都可能被抵消（20261211b PROTOCOL 18:28 追加）。**沿用**。
- **真實資料**：
  - CASTLE 5 株（H1395、H1437、H2009、HCC1937、HCC1954）都有 Illumina、ONT、HiFi 三種平台的拷貝數 profile（`/big8_disk/boyu114/benchmark_data/CASTLE/wakhan_zenodo_21611881/benchmarking.tar.gz` 內的 `profiles_{ilmn,ont,hifi}`；轉檔腳本含 Battenberg、HATCHet、PURPLE、SAVANA、Wakhan）。
  - HCC1395 有 ONT 5mCG／5hmCG 資料（`docs/index.md`）。
  - HCC1937 一律用去重表（使用者 12-11 的決定）。
- **文獻現成方法**：
  - DeCiFer（M19）：突變時序＋拷貝數狀態。
  - MutationTimeR：用多重性推增加前後。
  - B01：SV 事後放上樹。
  - B04：用讀數先後篩樹形。
  - 都在 `research/literature/` 下。

## 三條線
- **主線：分相拷貝數的精準度，能不能變成重建上的優勢**
  1. 寫外部程式 `cncall.py`（不改 diplosim）：每個拷貝數片段依真值狀態產生 germline 雜合位點讀數，再用最大概似估回整數狀態＋比例。兩種模式：
     - **SR**：short read 型，BAF 不分相、對摺，等位身分逐片段任意。
     - **LR**：long read 型，位點依 phase block 分相後加總；片段的等位身分和 SNV 的 HP 一致，phase block 外才任意。
  2. 片段長度與雜合位點密度：先用固定的文獻值（約 1 個雜合位點／1.5 kb），探索線拿到 CASTLE 實測後再換成實測分布。phase block 長度也取自文獻或實測。
  3. 比較組合，都在同一個分群程式下：
     - 真值 CN；
     - LR-CN＋HP（mclust8）；
     - LR-CN、無 HP（mclust9）；
     - SR-CN、無 HP（mclust9）——這組就是 short read 的實際處境；
     - SR-CN＋HP（交叉組）。

     這樣可以把「拷貝數來源」和「SNV 是否分相」兩件事拆開。
  4. 情境：
     - 隨機樹，subclone 拷貝數＋`--cn-contiguous`；
     - 設計樹 E1–E5；
     - 純度 0.5／0.7／0.9；
     - 深度 40／100／200×（加倍格才需要 200×）。
- **第二線：把 mclust8 的規則寫進 haploclone 預先分群**（使用者已同意）
  - 用 git worktree，從 haploclone main 開新 branch `precluster-segstate-20261211c`。
  - 新旗標預設關。完成條件：
    - `cargo test` 全過；
    - 預設輸出逐位元不變；
    - 在 E5 調參 seed 上和 `mclust8.py` 結果相符（嚴格一對一差 ≤ 2／20）；
    - 回歸組（E0、E3、subloh／submod）沒有變差。
  - 完成後，主線的分群改成用它跑。
- **探索線：真實 short read 與 long read 的拷貝數 profile 差在哪？**
  - CASTLE 5 株 × ilmn／ont／hifi，逐片段比較：差異發生在哪類片段（長度、subclone 比例、LOH、等位身分、加倍區）。廣泛找，不只確認一項。
  - 找到的差異回饋給主線 `cncall.py` 的誤差模型。
- **大膽點子（背景 job，和主線並行做到出結果）：diplosim 模擬 SV**
  - 開 diplosim 新 branch，預設關。在樹上加 SV 斷點：每個 SV 屬於一個 clone，有自己的 hVAF 讀數，可以和附近的 SNV 同讀數。
  - 測兩件事：「SNV＋SV」能不能多分出 clone；SV 與 SNV 同讀數的先後能不能約束樹形。
- **小試探**（各約 30 分鐘、一個背景 job）：
  - **T1 事件順序的上界**：在 20261211b 的 E5、T16 錯樹上，若已知每個 SNV 在增加之前或之後（真值），能排除多少錯的樹形。用來回答第 2 項值不值得做。
  - **T2 甲基化**：查文獻與 HCC1395 ONT 5mCG 資料，看 clone 特異甲基化的證據；先只做查證與一個小量測，不改模擬器。
- **上一輪「大膽但沒做」的處理**：
  - subclone 加倍用「加倍前／後」標籤：這次不做，主題換了，留著。
  - 共現配對比例當 CCF：不做，只涵蓋 16%。
  - 真實 short read 的可分相比例：併入探索線（CASTLE ilmn）。
  - mclust8 進 haploclone：第二線。
  - 60× 主幹加倍曲線：已在 T17 做完（60× 4／40）。
- **使用者給的方向**：12-11 晚的四項順序；haploclone 可以改。
- **新機制試探**：每 3 小時至少 1 個。

## 階段
- 階段 1：`cncall.py` 的陽性對照要先過，才拿它跑主線比較。條件是：深度很高、片段很長時，兩種模式都估回真值；深度很低時，SR 的誤差要大於 LR。

## 資源
- 同時程序上限 60（112 核，開場時負載約 9）。子代理的程式要先限制執行緒（上一輪負載曾到 150），每個程序設 `*_NUM_THREADS=1`。
- 計算量：一棵約 45 秒（4 種分群＋haploclone）；mclust8 在 200× 約數秒。每個比較格 20 棵 × 5 組合 ≈ 2 分鐘（PAR 30）。主線全格（隨機＋E1–E5）× 3 純度 × 3 深度 ≈ 54 格 ≈ 2 小時。
- 磁碟上限 30 GB，資料放 `/bip8_disk/boyu114/autoexp_20261211c_data/`（磁碟剩 1.7 T）。每個嘗試結束就刪中間檔。

## 規則
### 這次放寬的階段性限制
- haploclone 可以改：限於第二線的預先分群修正，在新 branch，預設關。

### 硬限制（不放寬）
- diplosim、haploclone 的改動都開新 branch，預設關、逐位元不變、`cargo test` 全過；不合併、不 push。
- main_work 只在 branch `autoexp/20261211c` 上 commit；不 push、不合併。
- 拷貝數用整數；輸入資料唯讀；不重新下載；不 commit 論文全文、PDF、金鑰或個人資料。
- 不動 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool` 的未 commit 修改；haploclone `exp/float-variants` 不再改動。

## 回溯
- 起點：tag `autoexp-start-20261211c`（從 main `d5ac89ac` 開）。這段期間的 commit 都在 branch `autoexp/20261211c`。

## 執行中調整
- 22:20 同時程序上限 60 → 90：m1s、m2_depth、rd400 各 PAR 30，加上 t3 評分與子代理（≤ 6）；都是單執行緒，112 核內（當時負載約 55）。
