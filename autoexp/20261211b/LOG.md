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

### 15:10 T1／T2 結果（保留組 o200＋o300，每情境 160 棵；`score/t1_paired.txt`）
| 情境 | F1 vs F0b oracle 差（p）／純找到較多的樹 | F1m2 vs F0m2（同分群程式）| 三組 seed 的 oracle 率 F0b／F1 |
|---|---|---|---|
| submod | +0.094（0.004）／26 vs 3 | +0.113（8e-6）／21 vs 2 | .31 .31 .34／.53 .40 .44 |
| subloh | +0.056（0.19）／18 vs 5 | +0.087（5e-4）／7 vs 1 | .38 .41 .41／.50 .42 .51 |
| subwgd | 0.006（1）／**0 vs 25** | 0／2 vs 7 | k_oracle 多為 NA |
- subclone 增加流失：HP 優勢和主幹版同級（主幹 cnmod 同分群程式 +0.17、這裡 +0.11）。subclone LOH：對 PyClone-VI 不顯著，同分群程式仍顯著。subclone 加倍：F1 全面輸給總讀數（意外 1）。
- 雜訊：三組 seed 的 oracle 率 SD 約 0.02–0.07（F1 submod .53／.40／.44 最大）→ PROTOCOL 門檻 0.05 偏低，檔尾追加。

### 15:10 T5 結果（o100，調參；多數狀態 vs ceil）
- subwgd：F1 子克隆純找到 2→14（ceil→多數），F0b 13→13、F1m2 18→20 → 多數狀態讓 F1 不再塌成 1 群，但 HP 沒有超過總讀數。submod／subloh：各組變化 ≤ 3 棵（低於雜訊）。
- 注意：oracle 由輸入拷貝數算，兩種轉換的 oracle 不能直接比，只用真值的純找到。
- 決定：主結論仍用 PROTOCOL 的 ceil；「subclone 加倍時 HP 預先分群要用多數狀態（或狀態＋比例）」列 REVIEW 給重建／前處理的建議。意外 1 → 已處理（原因與部分修正）。

### 15:10 T4 結果（o100＋o200；`score/t4_paired.txt`）
- HP 版（F1m3 vs F1m2）：六個情境全部 0 差、純找到 0 差 → 多重性先驗不是 HP 分群的瓶頸（HP 分群只擬合單拷貝 HP，多重性幾乎固定）。總讀數版（F0m3 vs F0m2）：都變差（cnwgdL 純找到 2 vs 17、subwgd 0 vs 38）→ 模擬裡的中間多重性是真的存在的，先驗 {1, c} 在模擬上不對。放棄條件成立（HP 版差 < 0.05）→ 不再追。真實資料是否較適合 {1, c} 留給真實資料（探索線）。

### 15:10 T3 結果（short read 型 100× vs long read 40×，o100＋o200，每格 80 棵；`score/t3.tsv`）
| 情境 | 40× 總讀數 | 40× HP | 100× 總讀數 | 100× 25% 可分相 | 100× 50% 可分相 | 100× 全分相 |
|---|---|---|---|---|---|---|
| cn11 純找到／樹全對 | 23／5 | 30／12 | **62／21** | 45／15 | 54／21 | 68／24 |
| cnmod | 24／7 | 38／13 | **62／13** | 56／9 | 61／16 | 84／13 |
| submod | 25／7 | 33／12 | **48／20** | 41／12 | 48／12 | 68／20 |
（純找到分母 240 個子克隆。）
- **意外 2**：100× 只用總讀數大幅勝過 40× 加 HP（純找到 62 vs 30–38）：在這些格子，深度比 HP 重要。同深度時 HP 仍有幫助（40×：23→30、24→38、25→33；100×：62→68、62→84、48→68）。
- **意外 3**：100× 只有部分 SNV 可分相（25%、50%）比完全不分相還差（主幹切開 44–50 vs 11–28）：haploclone 預先分群把沒 HP 的 SNV 事後指派，部分分相時主幹被切開。
- 假設：short read 可分相比例 25–50% 是推估，未查實測。

### 15:10 設計樹 D 組結果（`score/design_paired.txt`、`score/design.tsv`）
- 四個方法在 D0–D5 幾乎全失敗：子克隆純找到 0–2／160，群數＝資訊極限 0–8／40。D0（沒有拷貝數）也一樣 → 不是拷貝數造成，是設計的 CCF（0.5、0.35、0.25、0.2）擠在資訊極限（k_detect 4／5）。HP 在 D1–D3 讓 oracle 多 8–10／80（p ≈ 0.01），但絕對值太低無法解讀；D4、D5 全 0。
- **意外 4**（設計失誤）：寫定設計時沒有先量資訊極限。→ 加一組 E 設計（同樣事件、CCF 拉開：C2 0.7、C3 0.35 在 C2 下、C4 0.2 與 C2 兄弟；E4 加倍改放 C2 讓加倍 clone 夠大）。D 組保留不刪。

### 15:11 E 組假設卡（job `e_grid`；重跑 `bash autoexp/20261211b/run_e.sh`）
- 預期：E0 F1 比 F0b 多分對（同 cn11）；E1／E2／E3 F1 優勢 ≥ E0；E4（C2 加倍、CCF 0.7 → bulk 平均拷貝數 1.7 → ceil 2）F1 塌成 1 群（意外 1 重現）；E5 全失敗。
- 放棄條件：E0 F1 子克隆純找到 < 20／80 個子克隆 → 樹仍太難，改看 T1 隨機樹。

### 15:16 verify_1（T3 獨立驗證，`verify_1/REPORT.md` 子代理原文）
- 確認：同 seed 的 40×／100× 真值逐位元相同；純找到 62／30、62／38、48／33 重算一致；12 個格子 100× 總讀數都領先，兩組 seed 一致。
- 過度宣稱：(1) 「純找到」不罰多切，100× F0b 多切 57／240 vs 40× F1 23／240；樹全對 21／13／20 vs 12／13／12（cnmod 打平）。(2)「同深度 HP 仍有幫助」只在純找到成立，樹全對 57 vs 54、主幹切開 HP 較多（78 vs 56）。(3) F1sr 主幹切開是 30–50（不是 44–50）；「部分分相比不分相差」主要來自 haploclone 預先分群：只用已分相 SNV 擬合，未分相 SNV 用 m∈{1,2}、拷貝數 max(cn1+cn2, 2) 指派，1+1 區 m＝2 不可能（未分相主幹 SNV 被放錯 12% vs 已分相 5–6%）。(4) 缺「同一分群程式、只差 HP」的對照。
- 更正 SURPRISES 2、3 的敘述；意外 3 的原因 → haploclone 預先分群的未分相處理（REVIEW 改進建議，和 20261211 的 #2 同一處）。

### 15:16 T3b 假設卡：同分群程式對照（job `t3b_same`；重跑 `bash autoexp/20261211b/run_t3b.sh`）
- 重用 t3 的 in：mclust2 F0m2（無 HP）／F1m2（HP）在 40× 與 100×；100× 另跑 F1m2sr75／F1m2sr50（mclust2 的未分相 SNV 用總讀數＋總拷貝數，m 依拷貝數，沒有 m＝2 的錯）。
- 預期：40× F1m2 vs 100× F0m2：仍是 100× 較好（深度主導）；同深度 F1m2 > F0m2；F1m2sr 介於 F0m2 與 F1m2 之間（部分分相不再比不分相差）。
- 放棄條件：100× F0m2 ≤ 40× F1m2 → 意外 2 是 PyClone-VI vs haploclone 的差，不是深度。
