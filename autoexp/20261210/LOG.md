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
