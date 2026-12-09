# PhyClone 相關論文（Connected Papers）與 autoexp 候選方向

建立：2026-12-09。來源：使用者從 Connected Papers 以 PhyClone 為中心搜得 41 筆，去重後新收 29 篇（M13–M43；M18 未用，M28 併入 M23）。已在庫：M01 PhyClone、M11 MyClone、M12 Orchard、T23 Liu、T24 Tarabichi。每篇的「autoexp 可能方向」在各自 `summary.md`，本頁依問題彙整，供 autoexp 開場與外圈篩選讀。〔推論〕＝整理者判斷。

只讀摘要（缺全文）：M20 DETOPT、M34 Arborist（bioRxiv 擋自動下載，需手動放 PDF）、M22 Sclust（付費）、M32 PICTograph（只有摘要＋轉述）。M39 CONIPHER 讀的是預印本。

## 問題 1：5 個 clone 分不開（少切）

| 方向 | 來源 | 便宜的第一步 |
|---|---|---|
| 先判斷是資料極限還是選群太保守：比較真值分群與選出的少群模型的似然；若少群似然已較高，就是資訊極限 | M33、M42、M13 | 34 棵群數 ≠ 5 的樹，算真值 5 群 vs 選出模型的對數似然；或固定 K＝5 跑 EM |
| 群數改用 sum rule 約束下的邊際似然（K＝4 vs 5），只處理 bootstrap 邊界案例 | M30、M31 | 1 棵 CCF 差 < 0.05 的樹試算 |
| 先建 SNV 樹（hVAF＋共現）再在樹上切群，CCF 相近的兄弟 clone 可分開 | M15、M12 | 被併的兩個真 clone，統計跨群 read 共現 11 的比例 |
| 被併的 clone 若帶私有 CNA，用 HP 深度偏移當第二條碼 | M27 | 數 40 棵中被併 clone 帶私有 CNA 的比例，接近 0 就放棄 |
| 拿 pyclone-vi 當基準（hVAF 當單倍體輸入） | M29 | 40 棵樹數群數剛好 5 的棵數，對照 6／40 |

## 問題 2：subclonal 拷貝數讓分群多切（文獻最多）

| 方向 | 來源 | 便宜的第一步 |
|---|---|---|
| 「CN 造成的假群」併回規則：多出的群若落在 CN 期望峰、或集中在 subclonal CN 區段／少數染色體，就併回 | M39（已發表規則）、M23、M24、M36 | 已知多切的樹，算多出群 vs 真群落在 subclonal CN 區段的 SNV 比例 |
| 受 CNA 影響的 SNV 只能分派到既有群（群 × CN 前／後 × 是否流失），不參與選群數 | M20、M19、M42 | 真值樹當基底，比放置正確率 vs 現行 m 分派 |
| E-step 同時選群與每個 SNV 的基因型（DCF 取代 CCF） | M19 | 真值群中心當 oracle，數多切群減少幾個 |
| 用 HP1／HP2 各自深度估小數 HP CN（haplotype-specific BAF），取代整數 CN 輸入；不確定的位置先排除 | M25、M26、M41 | 既有含 CNA 模擬算 HP 深度比和真值的相關 |
| subclonal CN 事件掛到哪條邊當潛變數（一段、兩種掛點起步） | M37、M27、M38 | oracle：真值 CN 事件掛上 clone，看多切是否消失 |
| 量化「固定 m」假設造成多少多切（固定 m／現行／真值 m 三者比） | M22、M21 | 5 棵樹 |

## 問題 3：真實資料要外給 ρ

| 方向 | 來源 | 便宜的第一步 |
|---|---|---|
| 1+1 區 germline 雜合位點的 HP1／(HP1+HP2) 比擬合 beta-binomial 自動估 ρ（期望 0.5，與 clone 結構無關） | M19、M41 | HG008 一條染色體，和現行外給 ρ 比，差 1.5 倍內就採用 |
| 每群各估 ρ（指數先驗） | M33 | HG008 固定現有分群只估各群 ρ；差不到 2 倍就停 |
| 固定樹後對 ρ 做 profile likelihood（beta-binomial 損失） | M16 | 先確認 fastppm 的 ρ 介面 |
| 先用 CN 期望峰做 QC，只留通過分段再估 ρ；或檢查離散是否集中在 HP 不平衡段（那是 CN 錯，不是 ρ） | M23、M26 | HG008 一條染色體分平衡／不平衡兩組各估 |
| pyclone-vi `--precision` 掃描、取 ELBO 最大 | M29 | HG008 一次 |

## 問題 4：單一樣本樹形分不出（相容集合大）

| 方向 | 來源 | 便宜的第一步 |
|---|---|---|
| 把相容集合變成每棵樹的後驗（重要性抽樣／邊際似然），再乘共現似然，報告真樹名次 | M31、M30、M13 | bootstrap 群 CCF 當提案，看真樹排第幾 |
| 成對關係三態報告（一定祖先／一定不是／模糊），量化 HP 共現減少多少模糊對；或把 pair-pool 判定當 SubMARine 約束 | M17、M42 | 真值群＋sum rule 算模糊比例當基線 |
| 相容集合的共有邊、邊頻率（edge probability）排序，當 exact tree 以外的指標 | M39、M32、M21 | 40 棵樹真樹平均名次 |
| 用 subclonal CN 事件（線性 vs 分支的期望峰）當另一種邊證據刪樹 | M23、M38、M20 | 數相容集合 > 1 的樹中可涵蓋幾棵 |
| HG008：119 顆單細胞替候選樹排序（Arborist、B-SCITE）；模擬上限：加幾顆細胞真樹排第一 | M34、M35 | 先處理單細胞 VCF「沒 call ≠ 沒有」的問題 |

## 問題 5：模擬器真實性

| 方向 | 來源 | 便宜的第一步 |
|---|---|---|
| 「TRACERx 比 diplosim 淺」是框架還是移植造成：本機 Zenodo 有 401 棵真實樹與作者用同框架的 500 棵模擬樹，三組同一深度定義比較 | M40 | 讀 `20221109_TRACERx421_simulated_trees.table.tsv` 算深度 |
| diplosim 加 CONIPHER 式假 SNV 群當雜訊（使用者 12-09 已允許雜訊，預設關） | M39 | 10 棵樹加 5% 假 SNV，看會不會多一群 |
| diplosim 加成段 CNA、mirrored subclonal CNA（兄弟 clone 同位置各打一條 HP） | M24、M25 | 公式算 40× 下 hVAF 能否分開 |
| 用 TRACERx `subclone_mutation_evenness` 定義比 subclone SNV 均勻度 | M40 | 先確認欄位定義 |

## 整理者建議的起手順序〔推論〕

1. 問題 2 的「CN 假群併回」（M39／M23）：已發表、只需 Python 後處理、直接打 autoexp 20261208b 沒解決的意外 #9。
2. 問題 3 的 germline 雜合位點估 ρ（M19／M41）：資料現成、一次計算、可能直接取代外給 ρ。
3. 問題 1 的「資料極限 vs 選群保守」診斷（M33／M42）：決定 5 clone 還值不值得在分群上投入。
4. 問題 5 的 TRACERx 模擬樹深度比較（M40）：本機資料現成，回答意外 #3。
