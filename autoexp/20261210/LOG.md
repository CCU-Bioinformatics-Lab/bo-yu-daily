# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、走哪一軌。
新機制試探：<個數、最近一個的時間>；試探時間 <…>；升級後時間 <…>

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料（逐筆、分類）：<類別：哪幾筆、為什麼卡>
- 中間量（便宜、可直接量）：<…>，目前值 <…>
- 對症但被擋住的做法：<需要什麼授權；準備到哪>

## 2026-12-10

### 14:05 開始
- 起點 tag `autoexp-start-20261210`（ffe09962），branch `autoexp/20261210`；截止 2026-12-11 13:00。負載約 31／112 核，記憶體可用 330 GB，/bip8_disk 剩 1.7 TB。
- 凍結 binary：`autoexp_20261210_data/bin/diplosim_base`（diplosim `site-overdispersion` 7011306＝main＋三個雜訊選項，預設關）、`haploclone_base`（haploclone_precluster 08a1628＝main a4fb55f＋研究旗標預設關；只跑不改）。

### 14:07 第一步：真實端萃取（兩個 subagent 平行）
- subagent bulk：5 株（HCC1395、HCC1937、HCC1954、H1437、H2009）逐位點 haplotag 真值 SNV → `autoexp_20261210_data/real/bulk/<株>.snv.tsv.gz`、germline normal 表、共現對；找出 HG008 既有 HP 表。腳本 `autoexp/20261210/bulk/`。
- subagent trees：TRACERx 421、Morita、Miles、TCGA、PCAWG（＋Williams、Kamizela 描述用）統一成 tumors／edges／clones 三張表 → `autoexp_20261210_data/real/trees/`；腳本 `autoexp/20261210/trees/`。
- 我同時寫模擬端：配對模擬產生器與 `eval_tree.py`。

### 14:16 真實樹表完成（subagent trees）
- `autoexp_20261210_data/real/trees/{tumors,edges,clones}.tsv`；腳本 `autoexp/20261210/trees/`（build.py、sanity.py、README 寫每個定義）。
- 通過篩選：TRACERx 401、TCGA 3,421、PCAWG consensus／CliPP 各 1,901、Morita 65、Miles 34（完美系統發生才有樹）；Williams、Kamizela 只描述。
- 三個已知數字重現：TCGA N＝3 直線 122／1,125；TRACERx N＝3 直線 5／18；TRACERx 5 clone 深度 22／7／1。
- **直線比例差很大（N＝3／4／5）**：TRACERx 0.28／0.13／0.03、TCGA 0.11／0.01／0.01、Morita 0.95／0.59／0.46。單細胞（Morita）幾乎全直線，bulk 幾乎全分支 → 先記成意外候選，等基線出來看 diplosim 落在哪。
- 注意：Morita 的 clone＝一個 driver 基因、Miles＝panel 突變組合，N 受 panel 大小限制，和 bulk 的 N 不同義。
- subagent 留下 `autoexp_20261210_data/real/trees/work/`（兩個小 R 匯出檔，刪除被擋），收尾時列給使用者。
- 評估腳本 `tree_eval/eval_tree.py` 寫好；模擬每個真實腫瘤配 5 棵（輸入 N＋0、1、2、3、5），選觀測後 N 等於真實 N 的最小偏移。基線 3 個 seed：`job run base_s{1,2,3} -- python3 autoexp/20261210/tree_eval/sim_trees.py $D/real/trees/tumors.tsv $D/sim/base_s$s --bin $D/bin/diplosim_base --seed $s --jobs 12 --datasets TRACERx421,Morita2020_AML,Miles2020_myeloid,TCGA_Raynaud2018,PCAWG_CliPP`（D＝/bip8_disk/boyu114/autoexp_20261210_data）。

### 14:21 基線（3 seed，評估腳本已凍結；PROTOCOL 追加 2）
- 調參集平均 0.218（0.205／0.212／0.237）；保留集 0.291（Miles 雜訊大）。逐資料集 3-seed 平均：TRACERx 0.247、Morita 0.280、PCAWG CliPP 0.127、TCGA 0.095、Miles 0.486。
- TRACERx 觀測後 N 只有 35% 對得上真實 N（併入規則把多數 clone 併掉）；真實 TRACERx 的 clone CCF 最近間距中位數只有 0.014（多區域分得開很近的 clone）。
- TCGA S1：真值端點 0.37、最分支端點 0.10 → 真實 TCGA 樹形幾乎就是「最分支相容樹」。

## 目前瓶頸（14:22）
- 卡住指標的資料：TRACERx（調參集最大，S2 深度 0.37、S3 0.23）；Morita（0.28，但 65 個樣本、SD 0.047）。
- 競爭假設：
  - H1 觀測模型錯：多區域重建分得開 CCF 差 < 0.1 的 clone，上一輪的 0.1 間距併入規則不適用於 TRACERx。中間量：觀測 N 對上率（35%）。
  - H2 生成器錯：diplosim 大樹太淺（6+ 層模擬深度 3–4、真實 4–6）。
  - H3 CCF 生成（Dirichlet α＝1）讓間距分布不對。
- 中間量：TRACERx 觀測 N 對上率、6+ 層深度分布。

### 14:22 嘗試 1：多區域觀測模型只併 SNV < 5 的群（不用 CCF 間距）
- 假設卡（**補記**：跑之前只想好、沒先寫進檔案，違反規則，下次先寫）：
  - 預期：H1 對的話，觀測 N 對上率升到 > 70%，6+ 層深度往 4–6 移，TRACERx S2、S3 降；其他資料集不變（只改多區域）。
  - 其他解釋：去掉併入也可能只是讓模擬 N 變大、碰巧更像；用觀測 N 對上後的分層比較排除。
  - 依據：Frankell 2023 Methods「< 5 個突變的組不分群」（`lab_report/sim_vs_real/2026-12-06_five_datasets_method_check/README.md` 表格）；CCF 間距規則來自上一輪單樣本推理，沒有多區域依據。
  - 放棄條件：TRACERx 3-seed 平均改善 < 0.02。
- 指令：`python3 autoexp/20261210/tree_eval/eval_tree_a1.py $D/real/trees $D/sim/base_s$s $D/sim/base_s$s/score_a1`（模擬不重跑，只換觀測模型）。
- 結果：TRACERx 0.247 → **0.089**（S1 0.072、S2 0.114、S3 0.103、S4 0.066；3 seed）；觀測 N 對上率 35% → 74%；調參集平均 0.218 → 0.165。6+ 層深度分布幾乎重合（真實 3／4／5／6＝0.20／0.25／0.25／0.14，模擬 0.17／0.28／0.24／0.15）。
- 剩下的差在小樹：N＝3 真實 72% 星狀、模擬 28%；N＝5 真實深度 2 佔 73%、模擬 38%（真實各只有 18–30 棵）。
- 決定：暫定採用（只改觀測模型，保留集不受影響）；派獨立驗證後才寫成結論。

### 14:23 嘗試 2（探索）：PCAWG 單樣本觀測模型加 CCF 偵測下限
- 假設卡（跑之前寫）：
  - 現象：PCAWG CliPP S3（CCF 最近間距）0.18；真實間距中位數 0.55、模擬 0.36。真實 subclone CCF 第 5 百分位 0.20、25% < 0.30（看過資料，所以標探索）。
  - 依據：Dentro 2021 nrpcc ≥ 10 只偵測得到 CCF > ~0.3 的 subclone（`lab_report/sim_vs_real/2026-12-06_five_datasets_method_check/README.md:19`）。
  - 預期：模擬中 CCF 低的小 clone 被併掉，間距變大，S3 降 > 0.02；S4（SNV 份額）可能變差（剩下的 subclone 少、份額變大）。
  - 其他解釋：間距差也可能來自 CliPP 自己的分群解析度（CCF 差小的群被合併），不是偵測下限；兩者都會讓間距變大，這個嘗試分不開。
  - 參數範圍先寫定：下限 ∈ {0.2, 0.3}，兩個都要改善才採用。
  - 放棄條件：PCAWG CliPP 平均（S3＋S4）改善 < 0.02，或 S4 變差 > 0.05。
- 結果（14:24）：S3 **變差**：下限 0.2 → 0.265、0.3 → 0.313（基線 0.185）；S4 0.068／0.094。觸發放棄條件，不採用。
- 為什麼：真實間距集中在 0.23–0.69（第 1／9 十分位），模擬（+0 偏移）0.12–0.85，下限 0.3 後 0.13–0.62，中位數幾乎不動（0.358 → 0.344）。真實 subclone CCF 第 75 百分位只有 0.48，模擬有很多 CCF 0.6–0.95 的 subclone（和主幹間距小）。問題在「高 CCF subclone 被看見」，不是低 CCF 的偵測下限 → 記 SURPRISES 4。

### 14:25 嘗試 3（探索）：單樣本觀測模型的親子 CCF 解析度
- 假設卡（跑之前寫）：
  - 現象：意外 4；單樣本 bulk 可能分不開和親代 CCF 差 < g 的 clone（我們自己的預先分群在 40–60× 也是 CCF 差 < 0.05–0.1 分不開；PCAWG 約 30–40×、purity < 1，解析度更差）。
  - 做法：單樣本模型（PCAWG、TCGA 共用）的併入間距 0.1 改成 g；g ∈ {0.2, 0.3}（先寫定）。在 PCAWG（調參）定，TCGA S1（保留）只當檢查。
  - 預期：PCAWG S3 降 > 0.02（高 CCF subclone 被併進主幹，間距分布往 0.2–0.7 集中）；S4 可能小幅變化；TCGA S1 不變差 > 0.05。
  - 其他解釋：也可能只是把 N 壓小、靠偏移配對碰巧改善；看觀測 N 對上率與 +0 偏移的間距分位數。
  - 放棄條件：PCAWG 平均改善 < 0.02，或 TCGA S1 變差 > 0.05。
- 結果（14:25）：g＝0.2：PCAWG S3 0.185 → 0.155、S4 0.068 → 0.060（平均 0.127 → 0.108，改善 0.019，未達 0.02），但 TCGA S1 0.095 → 0.162（變差 0.067 > 0.05）。g＝0.3：PCAWG S3 0.192（變差）、TCGA 0.115。**不採用**。
- 附帶看到：g＝0.3 時 TCGA 最佳端點從「最分支」換成「真值」（0.115 vs 0.25）。TCGA 的 S1 會隨觀測模型的併入強度換端點，所以「TCGA 樹形＝重建偏好分支」（意外 2）不能單獨當結論，要等驗證。

### 14:26 嘗試 4：Morita 用「突變樹」觀測模型（每個節點＝一個 driver）
- 假設卡（跑之前寫）：
  - 現象：Morita（單細胞 SCITE）真實樹比模擬更直線：N＝5 直線 0.46 vs 0.18、N＝4 0.59 vs 0.39（基線 detail）。
  - 依據：Morita 的節點是一個 driver 突變（SCITE 突變樹；`autoexp/20261210/trees/README.md:40`、`:68`），不是 clone。同一個 clone 帶 k 個 driver 時，突變樹會畫成 k 個節點的一條鏈 → 直線比例天生較高。現行觀測模型把模擬 clone 直接當節點，定義不同。
  - 做法：每個模擬 SNV 以機率 q 成為 panel driver（q＝真實 N ÷ 模擬總 SNV，固定亂數）；每條邊的 driver 依序串成鏈；沒有 driver 的 clone 併進親代；細胞比例 < 1% 的 clone 先併掉。觀測 N＝driver 數，照舊用偏移配對（這裡改成每個偏移各抽一次 driver，選 N 對上的）。
  - 預期：Morita S1 直線比例上升、S1／S2 距離降 > 0.02（3-seed 平均基線 0.280）。Miles 不套（它的節點是突變組合＝clone）。
  - 其他解釋：直線比例上升也可能只是因為節點變多；S1 按 N 分層，可部分排除。
  - 放棄條件：Morita 平均改善 < 0.02。
- 結果（14:26）：Morita 平均 0.280 → 0.313（變差）；觀測 N 對上率 59／65 → 39／65。直線比例照預期上升但**過頭**：N＝4 模擬 0.97 vs 真實 0.59、N＝5 0.87 vs 0.46。機制方向對（突變樹讓直線變多），但「driver 和 SNV 成正比」錯：主幹帶一半 SNV，抽出一長串主幹 driver。不採用。
- 嘗試 2、3、4 連續失敗 → 觸發外圈。

### 14:29 外圈 1（方向 subagent 回覆；其他領域 subagent 還在跑）
- 方向 subagent 選「深入」，候選 A（單樣本相對主幹的解析度，意外 4）、B（driver 數不和 SNV 成正比，意外 5）、C（中間小 clone 被併掉讓鏈變星狀，意外 3；含 TRACERx 區域數的試探）。A、B 只重算既有模擬，先做。方向卡等其他領域回覆後寫。

### 14:29 嘗試 5（試探，候選 A）：單樣本把「和主幹 CCF 差 < δ」的 subclone 併進主幹
- 假設卡：
  - 和嘗試 3 不同：嘗試 3 對所有親子間距都放寬（TCGA 變差）；這次只動靠近主幹的 subclone（1 − CCF < δ），其餘照 0.1。
  - 預期：PCAWG 模擬中 CCF > 0.6 的 subclone 消失，S3、S4 降，PCAWG 平均 < 0.10；TCGA 同向或不變。
  - 其他解釋：真實腫瘤本來就少高 CCF subclone（生成器的 Dirichlet α 不對）；這個試探分不開，若成功要再用生成器端的對照檢查。
  - 參數（先寫定）：δ ∈ {0.15, 0.2, 0.25, 0.3}。
  - 放棄條件：沒有任何 δ 讓 PCAWG < 0.10，或 TCGA 變差 > 0.03。
- 結果（14:28）：PCAWG 平均（S3＋S4）δ 0.15／0.2／0.25／0.3 ＝ 0.111／0.109／0.116／0.127（基線 0.127）；TCGA S1 0.098／0.133／0.173／0.217（基線 0.095）。沒有 δ 讓 PCAWG < 0.10，δ ≥ 0.2 時 TCGA 變差 > 0.03 → 觸發放棄條件，不採用。δ 0.15 小幅改善 0.016（未達 0.02）。

### 14:28 方向卡（外圈 1）
- 動作：**深入**（方向 subagent）＋**換表示**（其他領域 subagent：Aldous beta-splitting 樹形族，一個平衡參數 β；β＝−2 鏈狀、0＝Yule 隨機二元樹、大＝平衡；Blum & François 2006 發現真實系統發生樹 β 約 −1）。
- 候選與取捨：
  1. B：driver 數固定（主幹 1＋Poisson(λt)、subclone 1＋Poisson(λs)），連回意外 5；只重算，先做。知識庫：Morita 節點定義 `autoexp/20261210/trees/README.md:40`。
  2. 生成器加 beta-splitting 分裂（diplosim opt-in 旗標 `--split-beta`；CONIPHER 的 split 是均勻隨機切），連回意外 3、5（小樹太深／AML 太分支）——**大膽點子，背景 job 做到出結果**。知識庫無 beta-splitting；腫瘤樹平衡度前例 Noble 2022（J1 指標）。
  3. C：TRACERx 小樹星狀和區域數的關係（驗證 subagent 已在查）＋ subclone SNV 份額 Dirichlet α_snv；等驗證回報再排。
  4. A（嘗試 5）已做，未過。
- 走哪一軌：B、C 內圈（深入）；beta-splitting 探索軌（新機制）。

### 14:29 verify_1 回報（`verify_1/REPORT.md`）
- 嘗試 1：PARTLY。同條件增益約 0.03（另一半只是 N 對上）；S3 被區域平均的假象撐著，不算證據；**增益全在 6+ 層，小樹變差**。維持採用（多區域只併 SNV < 5 有 Frankell 依據，同條件仍 > 0.02），但結論改寫成「大樹深度對上」，不說「TRACERx 觀測模型修好了」。
- 意外 2：數字對，但「是重建、不是生成器」不成立（單樣本分不開兩者）。SURPRISES 改寫。
- 意外 3：小樹幾乎都只取 2 區（N＝3 89%），2 區時私有 clone 天生是兄弟 → 星狀。下一步：多區域觀測模型要用每個腫瘤的區域數（候選 C 的區域版）。
