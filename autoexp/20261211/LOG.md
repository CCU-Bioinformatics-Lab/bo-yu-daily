# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、走哪一軌。
新機制試探：<個數、最近一個的時間>；試探時間 <…>；升級後時間 <…>

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料（逐筆、分類）：<類別：哪幾筆、為什麼卡>
- 中間量（便宜、可直接量）：<…>，目前值 <…>
- 對症但被擋住的做法：<需要什麼授權；準備到哪>

## <YYYY-MM-DD>

### <HH:MM> 開始
- 起點 tag、branch、資源狀況

## 2026-12-11

### 09:52 開始
- 使用者授權到 14:00；目標照提案；授權裝 PyClone-VI（0.1.6，`autoexp_20261211_data/venv_pyclone`；最新版要 Python ≥ 3.12；`python3 -m venv` 缺 ensurepip，改 `--without-pip`＋使用者 pip、`--ignore-installed` 裝相依）。
- branch `autoexp/20261211`、tag `autoexp-start-20261211`（從 main `ea211c90`）。凍結 binary：`autoexp_20261211_data/bin/`（diplosim main `cae2fbd`；haploclone `08a1628`）。
- 資源：112 核、負載約 5；/bip8_disk 剩 1.7 TB。

### 09:57 主線基線格（job `grid_main2`；重跑 `bash autoexp/20261211/run_main2.sh`）
- 假設卡：
  - 預期：cn11 重現 20261210b（HP 優於只用總讀數，特別是 0.5–0.8）；拷貝數情境下 F1 的優勢縮小或翻轉，cnwgd 最嚴重（EDA：加倍後 HP 預先分群只出 1 群）；純度越低 F1 越差（snv_hp＝NA 變多）。F1i（忽略拷貝數）在 cnwgd 反而比 F1 好。
  - 其他解釋：F0 與 F1 差異可能來自 PyClone-VI 和 haploclone 預先分群的分群方法不同（EM＋bootstrap 檢定 vs 變分推論），不全是 HP。→ 若 cn11 上差異和 20261210b 的「預先分群總讀數 vs HP」方向不同，要另做「同一預先分群、總讀數假 HP」對照。
  - 放棄條件：無（基線）。
  - 範圍：PROTOCOL 模擬格；ρ＝0。
- smoke test（seed 901–920，cnwgd 純度 0.3）：20 棵 × 2 組 24 秒；F0 多為 2 群、F1 全部 1 群。
- 09:56 第一次啟動 `grid_main` 的 cnloh 旗標語法錯，kill 後改 `run_main2.sh` 重跑（PROTOCOL 追加）。
- 時間更正：上面 10:10／10:12 是筆誤（`date` 為 09:56–09:57）。
- 負載：`grid_main2` 啟動後系統負載 84（PAR 20 × haploclone 2 執行緒＋PyClone-VI 的 numba 多執行緒），超過 README 的 40；跑中的腳本不改，之後的 job 加 `NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1`、PAR 15。每格約 45 秒，48 格約 36 分鐘。

### 10:00 第二線：diplosim branch `cn-pairs-20261211`（從 main）
- `66d2d08`：只搬 `--hp-rho`（從 realism 的 2ea80bf，拿掉依賴的 site-rho）。
- `ba2dc5d`：共現支援拷貝數。一條讀數來自某細胞那條 HP 的某一份拷貝：細胞權重＝比例 ×（兩位置該 HP 拷貝數平均），任一位置該 HP 拷貝數 0 的細胞不出讀數；每個位置 alt 機率＝突變拷貝／該 HP 拷貝，兩位置獨立（diplosim 每個位置的拷貝數事件本來就各自獨立）；跨越讀數期望值乘上平均 HP 拷貝數。移除「有拷貝數就拒絕」的檢查，改寫原測試為新測試。
- 檢查：`cargo test --release` 24 個全過；預設、含 CN、SNV-only 開共現三組 × 3 seed 和 main 執行檔逐位元相同（9／9）。凍結 `bin/diplosim_cnpairs`。
- 限制〔推論〕：diplosim 的位置沒有空間連續的 CN 片段，相鄰兩個 SNV 的拷貝數各自獨立；真實腫瘤相鄰 SNV 多在同一片段。共現在 CN 區的效果可能被低估或高估，結論要標明。
- A2（片段狀態）在 haploclone 只能逐 SNV 跑 MCMC（預先分群只在 base 模式），1,000 SNV 一棵 > 10 分鐘 → F3 降為小規模試探（少量樹、200 SNV）。

### 10:02 第二線 smoke（`convert2.py`、`run_grid2.sh`）
- `convert2.py`：沿用 convert.py，再依 `truth/genotypes.tsv` 給每個位置「狀態 a／b＋比例 phi」，相同狀態共用 segment_id（diplosim 沒有空間片段，見上方限制）。
- `run_grid2.sh`：diplosim_cnpairs＋convert2；F2＝F1＋`--pairs --segments --hp-data`（haploclone 只在「同片段、該 HP 兩狀態都 1 拷貝」時用共現）；PyClone-VI 限 1 執行緒。
- smoke：cnmod、純度 0.7、讀長 15 kb、150 SNV／Mb（約 1.2 對／SNV），seed 951–970：F1 群數對 6、樹全對 1、群對關係 40／50；F2 群數對 6、樹全對 4、群對 44／50（探索，只有 19 棵）。seed 966 模擬失敗（高密度抽到重複位置，diplosim 原本的檢查）→ 記 NA。

### 10:03 探索線 explore_1（subagent，背景）
- 問題：真實 5 株（Wakhan CN 段）非 1+1 區和 diplosim 差在哪；逐 CN 狀態量 hVAF 分布、增加／未增加 HP 的 SNV 比例、多重性、HP 深度比、沒 alt 讀數比例、共現模式。廣泛找差異，帶回候選特徵或模擬器改動。
- 中間檔 `autoexp/20261211/explore_1/work/`、`autoexp_20261211_data/explore_1/`；報告由 subagent 回傳，主代理照原文存 `explore_1/REPORT.md`。

### 10:10 explore_1 回報（`explore_1/REPORT.md`，子代理原文）
- 模擬對的：HP 深度比跟著拷貝比；給定多重性時 hVAF 峰位置正確。
- 5 個大差異：(1) 模擬的拷貝數是逐 SNV、不是逐片段；(2) 我剛做的「有拷貝數的共現」會產生不可能的四配子模式（因為兩個位置各自獨立抽）；(3) 真實多重性只有 1 或 c；(4) 增加前比例依片段不同，且「增加的 HP 上 SNV 比例 vs 多重性」可當 CN 呼叫的一致性檢查（3 株可信的通過、2 株可疑的不通過）；(5) 模擬加倍後 SNV 都在多數 HP。
- 決定：意外 2、3 直接影響第二線 → `cn-pairs` 分支的共現在拷貝數區不可用；smoke 的 F2 結果（樹全對 1→4）**作廢**（模擬的共現不合理）。要測共現，diplosim 需要「片段層級拷貝數＋每份拷貝有身分」→ 列為本輪的大膽點子候選，外圈決定。

### 10:12 o100（調參組）基線結果與目前瓶頸
| 情境 | 純度 0.3／0.5／0.7／0.9：群數對（F0 總讀數 · F1 HP · F1i HP 忽略 CN），每格 20 棵 |
|---|---|
| cn11 | 0·0·0 ／ 0·2·2 ／ 0·3·3 ／ 1·7·7 |
| cnmod | 0·0·7 ／ 1·4·3 ／ 2·4·5 ／ 3·6·3 |
| cnloh | 4·1·9 ／ 5·1·5 ／ 7·2·5 ／ 3·3·8 |
| cnwgd | 1·0·6 ／ 2·0·9 ／ 1·0·7 ／ 2·0·6 |
- F1i 的群數對多半是多切與少切抵消：主幹切開 20／20、多切 10–20／20（多重性被當成不同群）。
- 整體：三組都嚴重少切（under 5–20／20）；CCF 0.5–0.8 純找到幾乎都是 0。
- 中間量：自己 HP 為 1 拷貝的 SNV 比例（預先分群只擬合這些）：cn11 0.94–0.99、cnmod 0.70–0.74、cnloh 0.58–0.63、**cnwgd 0.00**；cnwgd 的 F1 20／20 都是 1 群。

## 目前瓶頸（10:12）
- 卡住的資料：
  - B1 cnwgd 全部 80 棵：F1 只出 1 群。原因：加倍後沒有單拷貝單倍型，預先分群沒有位點可擬合（中間量 0.00）。
  - B2 所有情境的少切（含 cn11）：純度 0.9 的 cn11 仍有 5／20 少切，純度 0.3 時 17／20；F0 一樣少切 → 可能是 40×、1,000 SNV 的資訊極限，或預先分群的 bootstrap 檢定太保守。
  - B3 cnloh：F1（1–3）比 F0（3–7）差：擬合只用 60% 的位點，其餘用 m／c 指派。
- 競爭假設：B1 是「輸入表示」問題（拷貝數絕對值 vs 相對倍性），可在輸入端修；B2 若是資訊極限，任何分群都救不了（看 k_detect 與 oracle）；B3 可能是 LOH 區 2+0 的 SNV 被錯指派（多重性 1 vs 2）。
- 對症但被擋住的做法：改 haploclone 預先分群，讓它擬合「每條單倍型的最低拷貝數」而非固定 1 → 硬限制不能改，記進 REVIEW 建議。

### 10:12 嘗試 1：倍性正規化拷貝數（`cn_scale.py`，特徵組 F1w；重跑 `bash autoexp/20261211/run_feat.sh <cfg_dir> 100 F1w "python3 autoexp/20261211/cn_scale.py" ""`）
- 假設卡：
  - 預期：解決 B1。cnwgd 的單拷貝比例 0→約 0.7（等同 cnmod），F1w 群數對 0→約 cnmod 的 F1 水準（4–6／20），多切增加（加倍後才發生的 SNV 多重性 1／2，hVAF 減半，可能被當成半 CCF 的群）。cnmod、cnloh、cn11 不變（base＝1，輸入逐位元相同）。
  - 其他解釋：若群數對上升主要來自多切與少切抵消，看 tree_exact 與主幹切開。
  - 放棄條件：cnwgd 四個純度合計群數對 < F0（6／80）。
  - 範圍：只在 cnwgd o100（調參）；通過後在 o200、o300 驗證。
