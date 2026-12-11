# LOG autoexp 20261211c

### 21:13 開場完成（branch autoexp/20261211c，tag autoexp-start-20261211c，截止 2026-12-12 13:00）
- haploclone exp/float-variants 的未 commit 修改照使用者指示 commit（1f10471）。
- 凍結：autoexp/20261211/eval_grid.py、autoexp/20261211b/strict.py（chmod a-w）。bin：/bip8_disk/boyu114/autoexp_20261211c_data/bin（haploclone_base、diplosim_main 0260625）。

### 21:13 假設卡：主線 M1 cncall.py（SR vs LR 拷貝數估計 → 重建）
- 預期：每片段數千個雜合位點時，兩種模式的整數狀態大多估對；差異集中在 (a) 鏡像的 subclone 等位不平衡（a=(2,1)、b=(1,2)：SR 的對摺 BAF 看不出換邊）、(b) φ 小、深度低的片段、(c) LR 的等位身分和 SNV HP 一致。所以重建差異預期只出現在 subclone LOH／換邊類情境（E2、E3、subloh），隨機增加流失格接近 0。
- 其他解釋：差異可能來自我設定的片段長度與雜合位點密度，而不是平台本身 → 掃片段長度（0.5／5／50 Mb）。
- 放棄條件：陽性對照（高深度、長片段）SR、LR 都估不回真值 → 先修 cncall；全部情境 SR-CN＋mclust9 與真值 CN 差 < 2／20 → 記為「抽樣層面沒差」，改測探索線給的模型錯誤版本。
- 掃描範圍：片段長度 0.5／5／50 Mb，雜合位點 1／1.5 kb，深度 40／100／200，純度 0.5／0.7／0.9，phase block N50 1 Mb（LR）。

### 21:13 假設卡：第二線 H1（mclust8 進 haploclone，subagent，worktree branch precluster-segstate-20261211c）
- 預期：新旗標在 E5 200× 調參 seed 上一對一和 mclust8.py 相差 ≤ 2／20；E0、E3 不變差。
- 放棄條件：實作後與 mclust8 差 > 5／20 且找不到原因 → 保留 mclust8.py 外部程式，記限制。

### 21:13 假設卡：探索線 X1（CASTLE ilmn／ont／hifi 拷貝數 profile 差異，subagent）
- 預期：平台間差異集中在短片段、subclone 片段、LOH 邊界；ilmn 的等位身分在片段之間任意。
- 放棄條件：三平台 profile 幾乎相同（不同 caller 的差異大於平台差異）→ 只回報、不回饋誤差模型。

### 21:13 假設卡：大膽 B1（diplosim SV，subagent，新 branch sv-20261211c，預設關）
- 預期：做得出「每個 SV 屬於一個 clone、有 hVAF 讀數、可和附近 SNV 同讀數」的輸出；之後測 SNV＋SV 分群。
- 放棄條件：到 03:00 還沒有能用的輸出 → 改成外部程式在模擬結果上加 SV。

### 21:18 T1 結果：讀數推得的「誰是 CN 事件 clone 的祖先」約束，上界（`t1_order.py`，真值；重跑見下）
- 做法：subclone 的拷貝移除事件（loss、cnLOH）落在帶 SNV 的那條 HP 上時，SNV 所屬 clone X 是否為事件 clone E 的祖先，會直接表現在 hVAF（祖先 → 少掉）。每對 (X, E) 至少 3 個 SNV 才算可觀測。計算符合 CCF 加總規則的樹形數，加上約束前後比較。
- 設計樹 E2、E3、E5（各 3 seed）：3 → 1（都留住真樹）；E1（只有增加）0 個約束，3 → 3。
- 隨機樹（seed 101–120，預設）：**0 個約束**。原因：diplosim 隨機模式照 CONIPHER，`--prop-mutloss-positions` 預設 0，移除事件從不落在帶祖先 SNV 的 HP 上。→ SURPRISES 1。
- 隨機樹加 mutation loss（20 棵／組，平均樹形數 → 加約束後；唯一樹形數）：0.02：7.2 → 5.2，5 → 9；0.05：5.6 → 2.9，6 → 10；0.1：7.0 → 3.1，5 → 10。真樹一律保留。
- 決定：值得做成方法（T3：用資料推約束、選樹形），並在主線加 mutation loss 格。無 HP 時：祖先 clone 的 SNV 在 E 區會分成兩個 VAF 層（A 上的少、B 上的不變），總讀數也看得到但較弱 → T3 要同時比 HP 與無 HP。
- 重跑：`D=/bip8_disk/boyu114/autoexp_20261211c_data/t1`；模擬指令見本條上方的 bash 歷史（diplosim_main 隨機旗標＋`--prop-mutloss-positions {0.02,0.05,0.1}`、設計 E1/E2/E3/E5 seed 101–103），`python3 t1_order.py $D/<prefix>_* > t1_*.tsv`。

### 21:25 B1 完成（diplosim SV，子代理；摘要 `b1/REPORT.md`）
- branch sv-20261211c `2de33af`，`--n-sv N`，預設逐位元不變，cargo test 36 過；SV VAF 落在同 clone 的 SNV 群上。binary `bin/diplosim_sv`。
- 下一步（B2）：SNV＋SV 分群 vs 只用 SNV；SV–SNV 同讀數的先後。預期：SV 只是多幾個標記，價值約等於多幾個 SNV；同讀數先後才可能是新訊號。

### 21:25 T3 初步（E2 40×，`t3_tree.py`）
- 40× 的群很混（例如 C3＋C4 併成一群），約束會跟著錯群走；HP 版 2／20 唯一且對，NOHP 版的群數較少、反而較常選對。修正：主幹群不當 X、一對一改用 strict.py 規則。改在 100× 的 mutation loss 格評估（job t3_randml100p9）。

### 21:25 M1 中途（40×／100× 部分格，`summ.py`）
- 拷貝數狀態正確率（以 SNV 加權、不計方向）：LR 0.955–1.00，SR 0.89–0.96。
- 重建差異小：純找到 T8／L8／S8 在同一格大多相差 ≤ 3；HP（\*8）vs 無 HP（\*9）的差比 CN 來源的差大。一對一在 40×／100× 都很低（0–7／20），檢定力不足 → 等全格與 200×。

### 21:30 X1 完成（CASTLE 5 株，`x1/REPORT.md` 子代理原文）
- 同一工具（PURPLE）short vs long 的等位狀態不一致只有 4.7%，不比 ONT vs HiFi（6.6%）大；斷點、LOH、主要 HP 方向都相同（給定同一份分相 VCF，Illumina 的主要 HP 和 long read 一致 ≥ 99.5%）。
- 最大誤差是工具與倍性解：約 22% 的執行選到不同倍性解（Wakhan 0／8 最好）；Illumina 工具彼此差約 20%。subclone／非整數狀態幾乎不能重現（Wakhan ONT vs HiFi 重疊 0.14–0.50）。
- 對主線的含意：「long read 拷貝數比較準」在真實資料不成立（同工具時）；long read 的優勢只剩「分相本身」（short read 要靠參考面板分相，CASTLE 沒測）與 Wakhan 的倍性解較穩。→ SURPRISES 2。主線 M1 的 SR 模式（不分相）比真實有分相 VCF 的 Illumina 悲觀，記為限制。

### 21:42 M1 結果（調參 seed，純度 0.7＋0.9 合計 40 棵／群組；一對一／純找到；`m1_summ.tsv`，重跑 `bash run_m1.sh`、`bash run_m1b.sh`）
| 群組 | T8 真值CN＋HP | L8 LR-CN＋HP | S8 SR-CN＋HP | T9 真值CN 無HP | L9 LR-CN 無HP | S9 SR-CN 無HP |
|---|---|---|---|---|---|---|
| E1 100× | 21/71 | 13/64 | 13/64 | 12/38 | 7/34 | 8/35 |
| E2 100× | 33/93 | 33/95 | 36/94 | 16/60 | 17/61 | 17/61 |
| E3 100× | 22/75 | 22/75 | 10/52 | 7/49 | 7/49 | 7/49 |
| E5 100× | 2/25 | 7/27 | 7/25 | 3/15 | 8/17 | 6/14 |
| E5 200× | 38/104 | 38/105 | 40/115 | 37/107 | 37/104 | 36/101 |
| 隨機 100× | 9/38 | 5/38 | 2/36 | 4/35 | 4/33 | 4/34 |
| 隨機＋mutation loss 100× | 4/30 | 3/29 | 1/25 | 2/20 | 1/21 | 1/18 |
- 40× 全部接近 0（略）。
- **CN 來源幾乎不影響**：L9 ≈ S9 在每個群組（差 ≤ 2）。和 X1 真實資料一致（SURPRISES 2）。主線原假設「long read 拷貝數較準 → 重建較好」不成立 → 主線方向完成（負面結果）。
- **HP 才是差別**：L8 vs S9（long read 現實 vs short read 現實）E2 33 vs 17、E3 22 vs 7、E1 13 vs 8；E5 200× 38 vs 36（加倍時 HP 不重要，同上一輪）。
- 例外：E1（subclone 增加）T8 21 → L8 13：HP 路徑對 φ 誤差敏感（無 HP 路徑也從 12 → 7）。S8 在 E3 掉到 10：SR 片段方向隨機，和 SNV HP 對不上（真實資料中方向來自分相 VCF，這個組合不實際）。

### 21:42 M2 假設卡（job m2_depth；保留 seed 301–320；重跑 `bash run_m2.sh`）
- 問題：short read 現實（S9）加深到 150／200／300×，能不能追上 long read（L8）在 60／100×？這是「比加深更有用」的判準（PROTOCOL）。
- 預期：E2、E3 中 S9 到 200× 仍低於 L8 100×（HP 給的是「哪條 HP 被移除」的身分資訊，加深給不了）；E1 S9 在 150–200× 追上；E5 無差。
- 其他解釋：S9 的低分可能來自 mclust9 的多重性上限設計（不是資訊不足）→ 對照 T9（真值 CN 無 HP），若 T9 也加深追不上，才算資訊差。
- 放棄條件：S9 200× ≥ L8 100× 在 E2、E3 → HP 只等於加深，記負面結果。

### 21:43 目前瓶頸
- 瓶頸 A（群層級）：隨機樹 100× 時，一對一只有 1–9／40；設計樹 E2、E3 有 HP 時 22–33／40。卡住的樹：subclone CCF 接近（差 < 0.15）、或 subclone 小（< 0.2）而被併進鄰居群。中間量：每棵樹「真 clone 被併的對數」。
- 瓶頸 B（樹形層級）：群都對時，單樣本的 CCF 加總規則仍留多個樹形（E 組 3 個；隨機 5 clone 平均 7–16 個）。haploclone 在真群上的 tree_exact 待 tc_b。中間量：加總規則相容的樹形數、約束數、約束正確率。
- 競爭假設：
  (1) 樹形錯主要是 haploclone 搜尋或評分的問題，不是資訊不足（若 sum_unique_true > haploclone tree_exact 即是）。
  (2) 讀數推的祖先約束（T3）是 long read 特有的樹形資訊；無 HP 時較弱（E3 HP 9 vs 無 HP 3）。
  (3) 隨機樹的低一對一主要是設計上的資訊極限（CCF 太近），任何特徵都救不了。
- 接下來的嘗試：M2（加深 vs HP，保留組）、T3 在真群上的完整評估（tc_b）、T3 接到資料群的流程（需要群先對）。

### 21:47 redteam1（`redteam1/REPORT.md` 子代理原文）與處理
- 採納：(1) M2 缺 T9 對照與較強的無 HP 基線 → run_m2b.sh 加 T9s、F0b（PyClone-VI）；(2) HP 理想化（0% 未分相）→ 加 U8s（10% SNV 成片段未分相）；(3) 有效樹數：純度 0.7／0.9 是同一批樹，E 組是同一棵設計樹 → 之後檢定以 seed 為單位（同 seed 兩純度合併計），PROTOCOL 追加；(4) 失敗型態多是「群數對、SNV 分錯群」→ 中間量改成每群純度／錯分 SNV 數；(5) 等成本深度：M2 也加深 L8。
- **新發現（SURPRISES 3）**：mclust8 的 EM 只有 3 個起點，常卡局部最佳（K=3 的 ll 比 K=2 差）。改成 mclust8s／9s（20 起點＋巢狀），s104 從 K=2 變成正確的 K=3（1.0／0.82／0.56）。每棵約 33 秒。
- 間距掃描（0.1／0.15／0.2）：記下，M2 之後做。
- 重跑 M1 調參格（job m1s）：`bash run_m1s.sh`；M2b：`bash run_m2b.sh`（等 m2_depth 完成）。

### 21:50 H1 完成（haploclone `--precluster-segstate`，`h1/REPORT.md` 子代理原文節錄）
- branch precluster-segstate-20261211c（`6c3a016`、`c2b80d3`），預設逐位元不變，cargo test 過。binary `bin/haploclone_segstate`。
- 第二線完成條件達成：E5 一對一 38 vs mclust8 40／80（每格差 ≤ 1）；E0 78 vs 80；E3 70 vs 61（多了 split 起點）。haploclone 預設在 E5 0／80。
- 修 #7 有效：40% SNV 未分相時 flag 180／240 vs mclust8 112、haploclone 預設 112。
- 子代理也獨立發現 EM 起點敏感（呼應 SURPRISES 3）；flag 預設 3 隨機＋split 起點，E3 c100 p0.7 仍低於 haploclone 預設（11 vs 14）。
- 注意：haploclone_base 的 bootstrap 不理 RAYON_NUM_THREADS，最多 16 執行緒 → F1 類特徵要 taskset。
- 中間檔約 330 MB 因刪除被權限擋下而留著（h1/target_v2 等），收尾時列給使用者。

### 22:08 T3 在真群上（`t3_tc_summ.tsv`；重跑 `bash run_tc.sh '*' all` 後 `python3 t3_summ.py`）
- 每格 20 棵（seed 101–120）；「唯一且對」＝加約束後只剩 1 個樹形且是真樹；haploclone＝同一組真群交給 haploclone 的 tree_exact。
| 格 | 加總規則唯一且對 | T3 HP 唯一且對 | T3 無 HP | haploclone |
|---|---|---|---|---|
| E2 100× p0.7／p0.9 | 0／0 | 20／20 | 20／20 | 3／6 |
| E5 100× p0.7／p0.9 | 0／0 | 15／11 | 5／7 | 6／7 |
| E5 200× p0.7／p0.9 | 0／0 | 16／19 | 14／19 | 0／3 |
| E3 100× p0.7／p0.9 | 0／0 | 7／4 | 9／5 | 7／6 |
| E1 100× p0.7／p0.9 | 0／0 | 1／0 | 1／0 | 5／4 |
| 隨機＋mutation loss 100× | 8／8 | 10／10 | 10／10 | 11／11 |
| 隨機 100× | 3／5 | 3／5 | 3／4 | 9／10 |
- 解讀：群都對時，haploclone 的樹形大約是「在加總規則相容的樹形中猜一個」（E 組 3 個 → 約 1／3）。讀數推的祖先約束在有 subclone 拷貝移除時把樹形定下來（E2 20／20）。HP 的增益只在加倍（E5 100×：26 vs 12／40）；cnLOH 無 HP 也看得到（總 VAF 的缺口）。
- 錯誤：E1 約束 0／20 對 → 判斷錯：E1 的增加 clone 佔多數時（φ 被 convert4 記成少數狀態），「多數狀態 a 比 b 多」被當成 b 群的流失。E3 約束 2／3 對：兩個兄弟事件在同一片段（3 個狀態，convert4 只留 2 個）。隨機樹（沒有 mutation loss）幾乎沒有約束，haploclone 9–10 反而較好（T3 只在約束出現時有用 → 要和 haploclone 合併，不是取代）。
- 下一步：t3 v2：用全基因組最常見的克隆狀態當「祖先狀態」決定事件發生在哪一群（修 E1）；合併規則：haploclone 的樹若符合約束就用它，否則用約束最佳集中的一個。

### 22:10 外圈 1 啟動（觸發：主線方向完成——M1 負面結果）
- 主動找意外：極端觀測＝E2 真群時 haploclone 樹形 3–6／20 但約束 20／20；殘差＝randml 的 HP 路徑少分群（SURPRISES 3，已找到原因）；沒用到的資料＝X1 的雜合位點讀數表（可當真實噪音模型）、SV 輸出（B1）。對比探勘：E1（約束全錯）vs E2（全對）→ 事件群判斷錯（已在 t3 v2 修）。
- 派出：方向子代理（不帶 context，outer_1）、他領域借鏡子代理。
- 同時：t3 v2（基準狀態判事件群＋和 haploclone 合併）在真群上跑（job t3b_tc；重跑 `bash run_t3b.sh '*_c[12]00_*' tc TC`）。

### 22:12 T1b 試探（外圈 1 借鏡方法 1：同 HP 讀數配對的四配子規則當樹形約束；真群、觀測計數；`t1_pairs.py`）
- 5 clone 隨機樹 seed 111–120，讀長 20 kb；資料在 `/bip8_disk/boyu114/autoexp_20261211c_data/t1p/`。HG008 實測密度約 0.17 配對／SNV ≈ 每棵約 170–200 對（≈ snvs-per-mb 20）。
| 密度（SNV／Mb） | 深度 | 配對／棵 | 約束／棵 | 加總規則相容樹形 → 加約束 | 唯一且對 |
|---|---|---|---|---|---|
| 5 | 40× | 47 | 3.7 | 10.5 → 9.0 | 1 → 1 |
| 5 | 100× | 51 | 4.9 | 10.5 → 5.7 | 1 → 2 |
| 20 | 40× | 206 | 6.2 | 10.5 → 4.2 | 1 → 1 |
| 20 | 100× | 197 | 6.9 | 10.5 → 2.9 | 1 → 2 |
| 50 | 40× | 481 | 7.0 | 10.5 → 2.4 | 1 → 4 |
| 50 | 100× | 493 | 8.1 | 10.5 → 1.8 | 1 → 5 |
- 真樹一律保留。在實際密度下，配對把相容樹形砍到 1／3–1／2，但很少剩唯一一棵。和流失約束（T1）是不同來源，可以疊加。上一輪「共現對樹形沒用」的判斷是在群錯的情況下做的（候選 C：只差樹形的樹 6%）；群對時樹形才是瓶頸，條件不同。
- 成功判準（探索軌）：在調參資料上出現現有做法沒抓到的訊號 → 成立（相容集合縮小，和 haploclone 的 CCF 分數無關）。升級：之後做「流失約束＋配對約束」合併，接 haploclone。

### 22:14 外圈 1 方向卡（`outer_1/DIRECTION.md`、`outer_1/BORROW.md` 子代理原文）
- 動作：深入（方向子代理）＋換表示（借鏡：讀數層級似然比較候選樹＝bulk 版 SCARLET；四配子配對約束）。
- 候選與排序：
  1. D1 每對 SNV 數 × 深度的交叉點（HP@d vs 無 HP@1.5d）→ 直接回答主問題。知識庫：無直接文獻；20261211b T6 的深度換算做法可沿用。**做**（派回同一子代理跑探針）。
  2. B1 配對約束（T1b 已試探：實際密度下相容樹形砍到 1／3–1／2；findings Q7：HG008 約 5.3 SNV／Mb，共現上限和只看計數一樣——那是分群層級，這裡是樹形層級，條件不同）→ **升級**，和流失約束合併接 haploclone。
  3. D3 搜尋失敗 vs 資訊不足 → 防守性，**做**（新子代理）。
  4. D2 CN 誤差對約束的影響 → 在 D1 之後。
  5. B2 讀數層級似然比較候選樹（harp／SCARLET M36：`research/literature/papers/M36_scarlet_2020/summary.md`，loss-supported phylogeny）→ 是 T3 的原則化版本，排在 T3 v2 結果之後；如果 T3 v2 的合併規則已夠好，B2 當驗證。
- 沒去掉任何候選。連回意外：D1→1、D2→2、D3→3；B1、B2→1。
- 注意：T1b 的「密度 20 ≈ HG008」換算有疑：findings Q7 說 HG008 約 5.3 SNV／Mb，對應 T1b 密度 5 那列（約 0.05 配對／SNV，和 DECISIONS 的 0.17 不一致，可能是讀長分布不同）→ 以密度 5 與 20 當上下界。

### 22:18 D1 探針結果（`outer_1/D1_PROBE.md` 子代理原文）
- 放棄條件沒觸發。約束層級的 HP 價值（無 HP 要加深幾倍才追上，k*；n=24）：E2 2.6–3.6、E3 2.2–2.8（保留組也一樣）；E5 只有 0.9–1.8，但兩條 HP 都用（HPF）時 1.6–2.7。→ 在有 subclone 拷貝移除、且祖先 SNV 分散在兩條 HP 的情境，**HP 勝過 2.5× 深度**（主問題的第一個正面答案，配對層級、真群）。
- 機制修正：不是「每對 SNV 數」，而是 X 的 SNV 在兩條 HP 間的混合度（越接近 50／50，HP 價值越大）。randml 每對 82–87% 的 SNV 落在被移除的 HP → 總 VAF 也看得到缺口，HP 只值 1.2–1.7×。→ SURPRISES 4。
- 強的無 HP 基線（雙成分自由比例 LRT）反而比較差（錯誤率高）。
- 注意 HPF 的增益：在探針裡 X 的 CCF 是逐對估；T3 的 CCF 從克隆片段估，另一條 HP 的 SNV 在固定 CCF 下 LLR 為 0。所以 HPF 對 T3 的意義是「用同片段兩條 HP 一起估 CCF_X」，待驗。

### 22:20 隨機設計樹（RD；SURPRISES 4 的處理；`gen_design.py`、`run_g_rd.sh`、runner v3 `run_g3.sh`）
- 為何：隨機模式的拷貝移除事件與 SNV 的 HP 綁在一起；設計樹的事件是片段層級（片段內 SNV 兩條 HP 都有）。另發現：constant multiplicity 開著時，設計的 subclone 事件不能落在祖先的 SNV 上 → E 組只有「不是祖先」約束。RD 改用 `--constant-multiplicity false`。
- 生成：3 或 5 clone、主幹 600 SNV、主幹 2–4 個事件、每個 subclone 0–2 個事件（30–100 位置），型別在 7 種中均勻抽。
- T1 上界（真值，seed 401–420，100×）：3 clone 相容樹形 1.9 → 1.4；5 clone 9.6 → 4.0；20 棵都保留真樹。
- 假設卡（job rd400；重跑 `bash run_g_rd.sh`；OFF=400 調參、OFF=500 保留）：特徵 TC（真群）、T8s、L8s、S9s、T9s、F0b（PyClone-VI）。預期：L8s 一對一高於 S9s（HP 對片段事件的價值比 randml 大，D1：k* 2–3）；樹形層級 T3 v2 在 TC 上比 haploclone 多對 ≥ 3／20（5 clone）。放棄：L8s ≤ S9s ＋ 1 且 T3 ≤ haploclone → 片段層級事件下 HP 與約束都不比加深好。
