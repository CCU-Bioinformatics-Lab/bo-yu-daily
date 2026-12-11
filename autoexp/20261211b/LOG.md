# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、走哪一軌。
新機制試探：<個數、最近一個的時間>；試探時間 <…>；升級後時間 <…>

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料（逐筆、分類）：<類別：哪幾筆、為什麼卡>
- 中間量（便宜、可直接量）：<…>，目前值 <…>
- 對症但被擋住的做法：<需要什麼授權；準備到哪>

## 2026-12-11

### 14:28 開始
- 使用者 14:27：截止 22:00；目標照提案；上一輪 REVIEW 修改 commit 在 `autoexp/20261211`（`053e4b28`）。branch `autoexp/20261211b`、tag `autoexp-start-20261211b`。
- 凍結 binary：`autoexp_20261211b_data/bin/`（diplosim_cn4＝cn-pairs-20261211 `673d357`；haploclone_base `08a1628`）。PyClone-VI 沿用 `autoexp_20261211_data/venv_pyclone`。評估 `autoexp/20261211/eval_grid.py`（唯讀）。
- runner：`run_g.sh`（模擬→convert2→去 alt＝0→F0b／F1／F0m2／F1m2→eval；評分後刪 run／sim，留 in／clusters／MAP 樹／score）。

### 14:29 T1＋T2 假設卡（job `t1_grid`；重跑 `bash autoexp/20261211b/run_t1.sh`）
- 格：submod（增加 0.3、流失 0.1）、subloh（增加 0.1、流失 0.3、cnloh 事件）、subwgd（submod＋subclone 加倍），主幹比例 `--prop-gained-truncal 0.5 --prop-lost-truncal 0.5`；純度 0.3／0.5／0.7／0.9；o100／o200／o300（3 clone 10 棵＋5 clone 10 棵）。對照：20261211 gridF 的 cn11／cnmod／cnloh（同 seed、主幹事件）。
- 預期：subclone 拷貝數讓同一 SNV 在不同 clone 拷貝數不同 → 只用總讀數時 CCF 換算錯更多、多切；HP 預先分群只擬合「自己 HP 單拷貝」的 SNV，subclone 拷貝數區多半被排除後再用 m／c 指派 → F1 優勢至少不小於 20261211 的主幹版（+0.08–0.17 同分群程式）。subwgd：只有一個 subclone 加倍，主幹與其他 clone 仍有單拷貝 HP → F1 不會像 cnwgd 一樣全 1 群。
- 其他解釋：subclone 事件只占約 20% SNV（EDA），差異可能被 1+1 區主導 → 另外只在 subclone 拷貝數區 SNV 上算群純度（診斷）。
- 放棄條件：無（量測）。若 F1 vs F0m2 差 ≤ 0，記進 SURPRISES、找哪類 SNV 被指派錯。
- 雜訊：同一格三組 seed 的 oracle_ok 比例 SD 寫進 PROTOCOL 檔尾。


### 14:31 T3 假設卡：short read 對照（探索；job `t3_short`；重跑 `bash autoexp/20261211b/run_t3.sh`）
- 同一批 seed（真值不隨深度變）：40×＝long read（F0b 總讀數、F1 全部 SNV 有 HP）；100×＝short read 型（F0b 總讀數；F1sr75＝只有 25% SNV 可分相、F1sr50＝50%，用 `phase_block.py` 整個 SNV 去 HP，模擬「附近有生殖系雜合位點才可分相」；100× 也跑全分相 F1 當上界）。cn11／cnmod／submod × 純度 0.5、0.7 × o100＋o200（每格 40 棵）。
- 假設：short read 可分相比例約 25–50%（片段 ~400 bp 內有雜合位點的機率；未查實測，標假設）。
- 預期：100× F0b 比 40× F0b 好（深度）；40× F1 仍比 100× F0b 好（HP 解析度＞深度）；100× F1sr50 介於中間。
- 其他解釋：100× 的好處來自 CCF 解析度、和 HP 無關 → 看 100× F1（全分相）與 40× F1 的差，分開深度與分相的貢獻。
- 放棄條件：無（量測）。

### 14:32 T4 假設卡：多重性先驗限 {1, c}（探索；job `t4_mult`；重跑 `bash autoexp/20261211b/run_t4.sh`）
- `mclust3.py`＝mclust2（多重性加總、subclone 多重性 1）但先驗只允許 m＝1 或 m＝c（中間值權重固定 ~0），依據真實株多重性大多 1 或 c（20261211 explore_1）。F1m3（HP）、F0m3（總讀數）對 F1m2、F0m2，同一棵樹。格：新格 t4（cnmod、cnwgd、cnwgdL）＋重用 T1 格的 in（submod、subloh、subwgd）；純度 0.3–0.9；o100＋o200。
- 預期：模擬本身的多重性有中間值（加倍＋增加疊加，20261211 explore_1 中間 0.12）→ 在模擬上限 {1, c} 可能略差或不變；真實資料上才會有利。這是「模擬 vs 真實不一致時，先驗該跟誰」的量測，不是採用測試。
- 其他解釋：差異來自 EM 起點不同（同 seed 1，起點 pc 不同）→ 看 K 與 phi 是否只在邊界樹改變。
- 放棄條件：兩組在所有格差 < 0.05 → 結論「先驗不是瓶頸」，不再追。
- 資源：同時程序上限提高到 60（README）。

### 14:39 階段 1 完成：diplosim `--design`（`designs/REPORT.md`，子代理原文）
- branch `design-tree-20261211b`（`7b44109`、`568a1b2`、`8dc6928`）；binary `autoexp_20261211b_data/bin/diplosim_design`；不給 `--design` 時 78 個輸出檔逐位元相同（3 seed × 3 組旗標）；`cargo test --release` 30／30。
- 6 份設計（開跑前寫定）：同一棵樹 C1 主幹（600）→ C2 0.5（150）→ C3 0.25（100）、C5 0.2（50）；C1 → C4 0.35（100）。D0 無拷貝數；D1 C2 gain_B 200；D2 C4 cnloh_A 100；D3 C2 cnloh_A＋C4 cnloh_B（兄弟）；D4 C4 加倍；D5 主幹加倍＋C4 loss_A 100。
- 限制（子代理）：同一位置不能疊多個 clone 的事件；預設 constant multiplicity 下，subclone 事件不碰主幹或祖先支的 SNV（不造成突變流失）。
- 未完成：`designs/work/`（21 MB，未追蹤，`.gitignore` 已涵蓋 `autoexp/*/*/work/`）刪除被權限擋 → 收尾時列給使用者。

### 14:39 主線階段 2 假設卡：設計樹 D0–D5（job `d_grid`；重跑 `bash autoexp/20261211b/run_d.sh`）
- 每份設計 × 純度 0.3／0.5／0.7／0.9 × seed 101–120（101–110 調參、111–120 保留）；F0b、F1、F0m2、F1m2。
- 預期：D0 和 20261211 cn11 同級（F1 > F0）；D1（subclone 增加）：只用總讀數時 C2 的 SNV 在增加區 VAF 上升 → 和 CCF 換算混淆、多切；F1 若 C2 的增加在 B、SNV 在 A，HP 讀數不受影響 → F1 優勢變大。D2／D3（subclone LOH）：總讀數的拷貝數（bulk 混合）用 ceil 整數化 → CCF 偏；HP 可直接看出哪條 HP 少了。D4（subclone 加倍）：C4 的 SNV 在 C4 內是 2／4 拷貝；F1 預先分群只擬合單拷貝 HP → C4 可能被排除後亂指派。D5：所有 HP ≥ 2 拷貝 → F1 預期 1 群（同 20261211 cnwgd）。
- 其他解釋：一份設計只有一棵樹形，結果可能只反映這棵樹（C3 0.25 vs C5 0.2 很近）→ 用每個 clone 是否被純找到（逐 clone）解讀，不只看群數。
- 放棄條件：無（量測）；D0 若 F1 ≤ F0 → 設計樹形本身太難，記 SURPRISES、改看逐 clone。

### 14:49 T1／T2 前段（o100＋o200，每情境 3 clone 80＋5 clone 80 棵）
| 情境 | F0b oracle | F1 | F0m2 | F1m2 | 純找到 F0b／F1／F0m2／F1m2（全部子克隆）|
|---|---|---|---|---|---|
| submod | 50／160 | 74 | 22 | 44 | 43／63／45／67 |
| subloh | 63 | 74 | 33 | 42 | 41／55／42／52 |
| subwgd | 5 | 7 | 4 | 4 | 34／**4**／45／38 |
- 對照 20261211 主幹版（o200＋o300）：cnmod F1 66 vs F0b 49（＋0.11）、cnloh 84 vs 59（＋0.16）。subclone 版：submod ＋0.15（持平）、subloh ＋0.07（縮小）。
- **意外**：subclone 加倍時 F1 子克隆純找到 4／477，比只用總讀數（34）還差。診斷：subwgd p0.7 o100 的 HP 輸入裡 97% 的 SNV 自己 HP 拷貝數 > 1（submod 只有 24%）。原因：convert2 把 bulk 平均拷貝數取 ceil，加倍 clone 只占一部分細胞（例 CCF 0.37 → 平均 1.37 → 2），整個腫瘤就被當成沒有單拷貝 HP。→ SURPRISES 1。

### 14:49 T5 假設卡：整數拷貝數改用「多數細胞的狀態」（探索；job `t5_major`；重跑 `bash autoexp/20261211b/run_t5.sh`）
- `convert3.py`：major／minor 與 cn_hp1／cn_hp2 改成占最多腫瘤細胞的 (A, B) 基因型（像只報克隆主狀態的 CN caller），其他不變。測試樹：subwgd seed 1 的自己 HP 單拷貝比例 3% → 80%。
- 預期：subwgd 的 F1 回到 submod 的水準（加倍 clone 本身的 SNV 會被錯放，但主幹與其他 clone 可分）；submod／subloh 小幅變動（ceil 在 subclone 拷貝數區本來就偏）。
- 其他解釋：多數狀態在 subclone 事件區也會把 subclone 的 SNV 換算錯 → 看 over（多切）是否上升。
- 放棄條件：subwgd F1 oracle 仍 ≤ F0b → 問題不在整數化。
- 範圍：submod、subloh、subwgd × 4 純度 × o100（調參）；有效再上 o200／o300。注意：20261209 選 ceil 是在別的情境（主幹 subclonal CN 少），這裡是重新檢驗。
