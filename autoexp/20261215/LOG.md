# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定；放棄的補失敗類型（機制錯／瓶頸判斷錯／資訊上限／實作或資源／只量了上限＝未端到端）。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、多樣性（群數、最大一群佔比、禁用清單）、走哪一軌。
新機制試探：0

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料（逐筆、分類）：<類別：哪幾筆、為什麼卡>
- 中間量（便宜、可直接量）：<…>，目前值 <…>
- 對症但被擋住的做法：<需要什麼授權；準備到哪>

## 2026-12-15

### 2026-12-15 15:53 開始
- 起點 tag `autoexp-start-20261215`（fef6f02b），branch `autoexp/20261215`。截止 2026-12-16 09:00。
- 開場 EDA：HG008 逐 read 統計（`eda/read_scan_all.py` → `eda/read_stats.py`，job eda_scan 約 4 分鐘；模擬對照 `eda/sim_stats.py` 7 棵）。結果見 README。
  重跑：`AUTOEXP_JOBS=autoexp/20261215/jobs job run eda_scan -- python3 autoexp/20261215/eda/read_scan_all.py autoexp/20261215/eda/snv_table.tsv /bip8_disk/boyu114/autoexp_20261215_data/eda/reads 30 ONT PacBio ONT_UL`；`python3 autoexp/20261215/eda/read_stats.py autoexp/20261215/eda/snv_table.tsv <reads> ONT PacBio ONT_UL`
- 主流做法：5 個獨立提案，4／5 群內單向不一致配對分裂＋逐 read 錯誤率（`iid/REPORT.md`）。
- diplosim readseed-20261214 重建（上一輪資料夾已不在），worktree `/bip8_disk/boyu114/autoexp_20261215_data/src/diplosim_rs`。
- 基線 job：`job run base_tune -- bash autoexp/20261215/base/run.sh tune 3001`。

### 15:54 探索線 X1：subclonal alt-alt 夥伴的差異（意外 1）
- 原因：private SNV 在 bulk 幾乎不存在（84% VAF < 0.02）， → 。不是 read 結構差異。
- 新訊號：HG008 bulk 可見 subclonal 很少（shared 類約 1,200 個中 VAF 0.05–0.4 約幾百），模擬 50% subclonal 且都在 0.1–0.4。這是「模擬的 subclonal 密度」和真實的差距；配對方法在真實 HG008 上的訊號上限會比模擬低。外圈時考慮：subclonal SNV 比例當評估條件（參數，不是固定值）。
- 第二線步驟 1 交給 subagent（indel 在 read 上的錯誤率，）。
