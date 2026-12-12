# autoexp 20261212

使用者授權（2026-12-12 10:26）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-12 14:00**。目標照提案；haploclone 分群相關修改可以做（新 branch、預設關）；diplosim signature branch 可以做；從 `autoexp/20261211c` 開 branch，skill 專案副本一起 commit。

## 目標
- **問題**：單一 bulk 樣本的 SNV 分群能不能做得更好：clone 數分對，且每個 SNV 指派到對的 clone（使用者 12-12：「先往分群看能不能改善得更好」）。
- 上一輪的定位：分群是整條流程的瓶頸。100× 時推論群一對一 17／80，代入真參數也只有 23／80；40× 時約 1–3／40。樹形的增益大多卡在這裡。
- 評估單位：一個模擬腫瘤（一份片段層級隨機設計 × seed）。探索線另用 HG008 真實資料（8 株 clone＋119 個單細胞 VCF 給出 SNV 的 clone 歸屬）。

## 主流做法（開場 5 個獨立 subagent 提案的分群；`iid/REPORT.md`）
- **主案 5／5：同讀數配對放進分群**（成對概似項、群內拆分檢定、不相容圖）。上一輪已失敗三次（T4c 拆群、C1c 選群數、T6 進 MCMC）；C3 量到連結只覆蓋 1–4% SNV、最大連通塊 ≤ 5%。
- **備案 4／5（另 1 個仍是配對）：subclone 拷貝數事件／多重性當錨點或第二維**。mclust8／8s 的片段狀態模型（情況 i／ii／iii）已經是這類做法。
- → 第一份禁用清單（探索線與第一次外圈）：1. 同讀數配對用在分群；2. 拷貝數片段狀態／多重性當分群的額外維度。條件改變（例如讀長、密度大幅提高）才可以重試。

## 已知背景（附來源；標明沿用、重新檢驗或不管）
- **分群是資訊極限，不是搜尋**：100 起點後搜尋失敗只有 2／80；真參數直接 E-step 一對一 HP 23、無 HP 12／80；失敗多是 CCF 接近的兄弟／親子被併（`autoexp/20261211c/d3/REPORT.md`）。**重新檢驗一部分**：D3 只用「BIC＋固定混合模型」定義上限。真參數下的硬指派會把小 clone 吸進 CCF 接近的大 clone，這是「這個模型＋硬指派」的上限，不一定是資料的上限（例如選群數準則、每群 ρ、指派規則都可能改變）。
- **SigTracer（M33）**：低深度時，群數比真值少的模型，似然就已經高過真參數，所以任何依似然的準則都難選對群數；用 ELBO 取代 BIC、每群自己的過度離散 ρ_j，在 CLL 實例修正了多切（`research/literature/papers/M33_sigtracer_2021/summary.md`）。**沿用**，主線的候選。
- **PyClone-VI 在 E1 的指派比片段狀態 EM 好**（上一輪意外 5，未處理完；`autoexp/20261211c/REVIEW.md`）。**重新檢驗**，主線的第一個診斷。
- **HP 在分群層級約等於 1.5–2 倍深度**；300× 不加配對仍分不開 CCF 接近的群（`research/findings.md` Q5）。**沿用**。
- **配對能偵測 CCF 相同的兄弟（C2），但不能指派 SNV（C3）**。**這次刻意不管**（禁用清單 1）。
- **mutational signature 分群（CloneSig、SigTracer）**：每個 clone 自己的 signature 組成，是 VAF 以外的每個 SNV 都有的資訊。diplosim 目前不產生三核苷酸背景。**第二線**。
- **評估**：嚴格一對一（`autoexp/20261211b/strict.py`）；可辨識真值計分（CCF 差 < 0.1 的親子合併，`autoexp/20261211c/collapse_pc_per.py` 的分群版要另寫）。**沿用**。

## 三條線（並行；外圈可以調整或寫理由推翻）
- **主線：縮小「推論群」和「真參數」之間的差距，並重新定義上限**
  1. 先把上限量清楚。開場 EDA：真參數硬指派（O8）一對一 4／20，和推論的 T8s 一樣；真 K 下 MAP 指派會讓小群變空。所以先試**指派規則**（依 EM 估出的群比例做配額指派、後驗閾值、保留小群），再分清「模型上限」和「資料上限」。
  2. 依診斷試：選群數準則（BIC → ICL／ELBO／held-out 似然）、每群 ρ_j、小群先驗（Dirichlet 濃度）、變分推論（PyClone-VI 型）。先處理意外 5。
  3. 40× 與 100× 都要有結果。
- **第二線：VAF 以外、每個 SNV 都有的資訊：clone 專屬的 mutational signature**
  1. diplosim 新 branch（預設關、逐位元不變）：每個 clone 一組 signature 權重，SNV 依權重抽三核苷酸類型。權重的範圍取自文獻（例如 subclonal APOBEC、治療後 signature），不用單一資料校準。
  2. 分群加 signature 類別項（CloneSig／SigTracer 型），量一對一與「CCF 接近但 signature 不同」時的增益。
  3. 注意：這不是 long read 專屬特徵。結論要標明；若有效，再問 long read 是否改變 signature 的可得性（例如難區的 SNV call）。
- **探索線：真實資料裡，clone 之間除了 VAF 還差在哪？**
  - HG008：用 119 個單細胞 VCF 給 bulk SNV 標 clone，在 bulk long read 讀數上逐項量不同 clone 的 SNV 差在哪：讀數層（鏈向、鹼基品質、讀長、soft-clip、HP block 長度、甲基化）、位點層（三核苷酸、複製時序、難區），和模擬的同一批量比。
  - 禁用：配對、拷貝數多重性。
- **上一輪「大膽但沒做」的處理**：
  - SV–SNV 同讀數連結、多拷貝 HP 配對、配對進 segstate EM：屬於禁用清單 1，不做。
  - Pore-C／Hi-C 遠距共現：沒有資料，不做。
  - 讀長分布、haploclone 輸出多個相容樹形：是樹形，不是分群，這次不做。
- **使用者給的方向**：先往分群看能不能改善得更好（12-12）。
- **新機制試探**：時間只有約 3 小時，至少 1 個（探索線或第二線）。
- **大膽點子（背景 job，和主線並行）**：第二線的 diplosim signature branch。

## 資源
- 同時程序上限 60（112 核，開場負載約 6）；每個程序 `*_NUM_THREADS=1`；haploclone bootstrap 要 taskset。
- 計算量：一棵模擬＋三種分群約 1 分鐘；每格 20 棵、PAR 30 約 2 分鐘。基線全格（3 組 seed × 40／100× × 純度 0.7／0.9 = 12 格）約 30 分鐘。
- 磁碟上限 30 GB，資料放 `/bip8_disk/boyu114/autoexp_20261212_data/`（磁碟剩 1.7 T）；每個嘗試結束刪中間檔。
- bin：diplosim main `0260625`、haploclone main `a4fb55f`、haploclone `precluster-segstate-20261211c`（worktree 在資料夾的 `src/`）。

## 規則
### 這次放寬的階段性限制
- haploclone：可改分群（預先分群、指派、選群數）相關程式，新 branch、預設關（使用者 12-12）。
- diplosim：可加 clone 專屬 signature（新 branch、預設關）。

### 硬限制（不放寬）
- diplosim、haploclone 的改動都開新 branch，預設關、逐位元不變、`cargo test` 全過；不合併、不 push。
- main_work 只在 branch `autoexp/20261212` 上 commit；不 push、不合併。
- 拷貝數用整數；輸入資料唯讀；不重新下載（HG008 用 yungjen114 的共用版）；不 commit 論文全文、PDF、金鑰或個人資料。
- 不動 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool` 的未 commit 修改。

## 回溯
- 起點：tag `autoexp-start-20261212`；這段期間的 commit 都在 branch `autoexp/20261212`，主線不動。
