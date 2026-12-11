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

### 10:10 主線基線格（job `grid_main2`；重跑 `bash autoexp/20261211/run_main2.sh`）
- 假設卡：
  - 預期：cn11 重現 20261210b（HP 優於只用總讀數，特別是 0.5–0.8）；拷貝數情境下 F1 的優勢縮小或翻轉，cnwgd 最嚴重（EDA：加倍後 HP 預先分群只出 1 群）；純度越低 F1 越差（snv_hp＝NA 變多）。F1i（忽略拷貝數）在 cnwgd 反而比 F1 好。
  - 其他解釋：F0 與 F1 差異可能來自 PyClone-VI 和 haploclone 預先分群的分群方法不同（EM＋bootstrap 檢定 vs 變分推論），不全是 HP。→ 若 cn11 上差異和 20261210b 的「預先分群總讀數 vs HP」方向不同，要另做「同一預先分群、總讀數假 HP」對照。
  - 放棄條件：無（基線）。
  - 範圍：PROTOCOL 模擬格；ρ＝0。
- smoke test（seed 901–920，cnwgd 純度 0.3）：20 棵 × 2 組 24 秒；F0 多為 2 群、F1 全部 1 群。
- 10:12 第一次啟動 `grid_main` 的 cnloh 旗標語法錯，kill 後改 `run_main2.sh` 重跑（PROTOCOL 追加）。
