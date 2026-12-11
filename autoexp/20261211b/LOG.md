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

### 14:35 T4 假設卡：多重性先驗限 {1, c}（探索；job `t4_mult`；重跑 `bash autoexp/20261211b/run_t4.sh`）
- `mclust3.py`＝mclust2（多重性加總、subclone 多重性 1）但先驗只允許 m＝1 或 m＝c（中間值權重固定 ~0），依據真實株多重性大多 1 或 c（20261211 explore_1）。F1m3（HP）、F0m3（總讀數）對 F1m2、F0m2，同一棵樹。格：新格 t4（cnmod、cnwgd、cnwgdL）＋重用 T1 格的 in（submod、subloh、subwgd）；純度 0.3–0.9；o100＋o200。
- 預期：模擬本身的多重性有中間值（加倍＋增加疊加，20261211 explore_1 中間 0.12）→ 在模擬上限 {1, c} 可能略差或不變；真實資料上才會有利。這是「模擬 vs 真實不一致時，先驗該跟誰」的量測，不是採用測試。
- 其他解釋：差異來自 EM 起點不同（同 seed 1，起點 pc 不同）→ 看 K 與 phi 是否只在邊界樹改變。
- 放棄條件：兩組在所有格差 < 0.05 → 結論「先驗不是瓶頸」，不再追。
- 資源：同時程序上限提高到 60（README）。
