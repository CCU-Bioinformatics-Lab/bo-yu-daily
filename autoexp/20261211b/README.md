# autoexp 20261211b

使用者授權（2026-12-11 14:27）：agent 在這段期間自行發想、執行實驗，直到 **2026-12-11 22:00**。目標照提案（三條線＋小試探 T1–T4）；上一輪 REVIEW 修改已 commit 到 `autoexp/20261211`（`053e4b28`），本 branch 從它開。

## 目標
- **問題**：subclone 自己有拷貝數事件（增加、流失、拷貝中性 LOH、subclone 加倍）以及全基因組加倍時，long read 的特徵（HP 分相、分相拷貝數、帶拷貝標籤的同讀數共現）能不能讓演化樹重建得更好？不限定序平台。
- 使用者 12-11 決定：diplosim 加「設計的演化樹」輸入（樹形、clone 比例、事件表），只取代隨機分配事件，下游讀數與真值沿用；預設關。下一輪必測 subclone 拷貝數事件（記憶 autoexp-next-run-decisions）。
- 雜訊只用一個參數 ρ（直接設定，haploclone 給 `--precluster-rho`）；拷貝數整數；haploclone 只跑不改。
- 評估單位：一個模擬腫瘤（seed 或一份設計樹 × seed）。

## 已知背景（每條附來源；沿用／重新檢驗／不管）
- 20261211 主線：1+1、主幹增加流失、主幹 LOH 下 HP 多分對 0.08–0.17（同分群程式）、子克隆純找到 18–26 vs 0–2；ρ 下仍成立；真實全開時 cnloh 只剩 +0.03（`autoexp/20261211/REVIEW.md`、`lab_report/haploclone_reconstruction/2026-12-11_cn_purity_longread/README.md`）。**沿用**為基線；這輪換到 subclone 拷貝數。
- **20261211 的拷貝數事件全在主幹**（`--prop-gained-truncal`／`--prop-lost-truncal` 預設 1）。**重新檢驗**：subclone 事件是這輪主線。
- 加倍時所有做法 0 分；haploclone 預先分群沒有單拷貝單倍型 → 1 群；上界試探：有 11 的配對只出現在同 clone 或祖先後代，不同支系 0 次（`autoexp/20261211/LOG.md` 12:16、`research/haploclone_improvements_2026-12-11.md` #1、#4）。**沿用**，第二線直接做成方法。
- 未分相讀數 30–40% 以上抹掉 HP 優勢；輸入端二項分配救回約一半（同上 #2）。**這次不管**（haploclone 不改）。
- 共現在一般情境只多 2–4 組群對（20261211 F2）；HG008 密度約 0.17 配對／SNV（`diplosim/DECISIONS.md` 12-08）。**沿用**。
- WGD 頻率：泛癌 clonal 49%、TRACERx 421 77%（subclonal 19%）、轉移 56%（`research/simulation_pipeline_research/truth_evidence_2026-10-25/05_tracerx_citation_check.md`、`research/literature/surveys/tumor_evolution_history_2026-11-05/claims/07.tsv`）。
- 文獻現成方法：polyphase（Schrinner 2020）用讀數配對分多倍體單倍型；BitPhylogeny（M08）把讀數組合當抽樣；B04 用讀數先後篩樹形。

## 開場 EDA（2026-12-11 14:05）
- `--prop-gained-truncal 0.5 --prop-lost-truncal 0.5`（4 clone、純度 0.7、增加 0.3、流失 0.1，seed 1–3）：每棵 1+1 600、主幹拷貝數 200、**subclone 拷貝數 200** 個 SNV（預設 1 時是 600／400／0）。convert2 與 haploclone 正常；seed 1 預先分群 2 群（真值主幹 600、子克隆 341／53／6）。
- diplosim 目前只能用比例隨機放事件；不能指定「哪個 clone、哪個位置、哪種事件」。

## 三條線
- **主線：subclone 拷貝數事件（隨機＋設計樹）下，HP 比只用總讀數好多少**
  1. 階段 1（設計樹輸入）：diplosim 新 branch `design-tree-20261211b`（從 `cn-pairs-20261211`），`--design <tsv>`：樹形（父子）、各 clone CCF、事件表（clone、SNV 數或位置範圍、事件：gain_A/B/both、loss_A/B、cnloh_A/B、wgd）。完成條件：預設輸出逐位元不變、`cargo test` 全過、一份設計樹的真值與 events.tsv 逐項對上設計。
  2. 階段 2：設計情境組（每份設計 × 純度 0.3／0.5／0.7／0.9 × 20 seed）：D1 subclone 增加、D2 subclone 拷貝中性 LOH、D3 兄弟 clone 各自 LOH 不同單倍型、D4 subclone 加倍、D5 主幹加倍＋subclone 流失、D0 對照（無拷貝數）。
  3. 隨機樹格（不等階段 1）：沿用 20261211 格與 seed，`--prop-gained-truncal 0.5 --prop-lost-truncal 0.5`，加 `--subclonal-wgd true` 一格。
  4. 特徵組沿用：F0b（PyClone-VI binomial）、F1（haploclone 預先分群）、F0m2／F1m2（同分群程式只差 HP）。
- **第二線（大膽點子，背景 job 做到出結果）：加倍時用讀數共現分群**
  - 外部程式（不改 haploclone）：用 `--pair-copy-reads` 的配對讀數，「有 11 → 同 clone 或祖先後代；配對讀數夠多卻沒 11 → 不同支系」當約束，和 hVAF 一起分群，再交 haploclone `-c` 建樹。比較 F0b、F1m2；先在 WGD 格（cnwgd、cnwgdL、D4、D5）跑。
  - 密度掃 HG008 實測（0.17 配對／SNV）與 2×、4×，量需要多少共現才有用。
- **探索線：真實 ONT 細胞株的加倍區，共現長什麼樣？**
  - 7 株（`autoexp_20261210b_data/real/bulk/`、`autoexp_20261210_data/real/bulk/`）用 Wakhan 段分出 2+2、3+1 等加倍區；量同 HP 30 kb 內體細胞 SNV 配對的密度、11／10／01 比例、hVAF 和模擬比；廣泛找和模擬不同的地方（不是只確認一項）。
- 可平行的小試探（各約 30 分鐘、一個背景 job）：
  - T1 隨機樹 subclone 拷貝數（上面主線 3）。
  - T2 subclone 加倍（`--subclonal-wgd true`）。
  - T3 short read 對照：總讀數 100×（＋部分 SNV 可分相，模擬 short read 的鄰近雜合位點分相）vs long read 40× HP（回答「short vs long」）。
  - T4 多重性先驗 {1, c}（F1m2 外部分群改先驗；改進清單 #5）。
- 上一輪「大膽但沒做」的處理：用拷貝標籤共現分群 → 第二線；多重性先驗 {1, c} → T4；成片段未分相 → 不做（haploclone 不改、這輪換主題，20261211 已有 phase_block 結果）；設計樹與 subclone 拷貝數 → 主線。
- 使用者給的方向：設計樹進 autoexp；subclone 拷貝數必測；「先確定主線和可以平行小實驗」。
- 新機制試探：每 3 小時至少 1 個。

## 階段
- 階段 1：`--design` 完成（條件見主線 1）。沒完成前，主線只跑隨機樹格（主線 3），不跑設計情境組。

## 資源
- 同時程序上限：40（112 核）。**14:35 提高到 60**：T1（20）、T3（15）、T4（15）與兩個 subagent（≤ 10、≤ 8）同時跑；每個工作都是單執行緒程序，負載仍在 112 核內。計算量：一棵約 45 秒（F0b＋F1＋F0m2＋F1m2，PAR 15）；隨機樹格 4 情境 × 4 純度 × 40 棵 ≈ 640 棵 ≈ 30 分鐘；設計組 6 × 4 × 20 ＝ 480 棵 ≈ 25 分鐘。記憶體不是限制。
- 磁碟上限：30 GB；資料放 `/bip8_disk/boyu114/autoexp_20261211b_data/`；中間檔每個嘗試結束就刪（`/bip8_disk/boyu114/autoexp_20261211_data/` 還有 18 G 等使用者刪）。

## 規則
### 這次放寬的階段性限制
- diplosim 輸入不只 CONIPHER 式參數：使用者 12-11 允許加設計樹輸入（選用，預設仍是隨機）。

### 硬限制（不放寬）
- haploclone 只跑不改（凍結 `autoexp_20261211_data/bin/haploclone_base`，複製到本輪 bin）。
- diplosim 改動在新 branch，預設關、逐位元不變、`cargo test` 全過；不合併、不 push。
- main_work commit 只在 branch `autoexp/20261211b`；不 push、不合併。
- 拷貝數整數；輸入資料唯讀；不重新下載；不 commit 論文全文、PDF、金鑰、個人資料。
- 不動 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool` 的未 commit 修改。

## 回溯
- 起點：tag `autoexp-start-20261211b`（從 `autoexp/20261211` 的最新 commit 開，沿用它的腳本）；這段期間的 commit 都在 branch `autoexp/20261211b`。
