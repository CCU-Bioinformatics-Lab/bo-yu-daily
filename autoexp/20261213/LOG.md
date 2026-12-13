# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、多樣性（群數、最大一群佔比、禁用清單）、走哪一軌。
新機制試探：0 個；試探時間 0；升級後時間 0

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料：pilot（暫定雜訊）全對 12 → 8／20；9 棵有假 SNV 自成的 clone；假 SNV 全進 clone。
- 競爭假設：(H1) 假 SNV 自成低 CCF clone → 群數多 1（HP 可救的前提是假 SNV 的 alt 跨 HP）；(H2) 假 SNV 混進真 clone、拉偏 CCF → 排樹錯；(H3) 真實假 SNV 大多單一 HP、VAF 中等（意外 1、2）→ HP 幾乎沒有可救的。
- 中間量：每棵樹假 SNV 自成 clone 的次數（spur）、假 SNV 進 clone 數、真 SNV 被判離群數（`score_noise.py`）。
- 對症但被擋住的做法：無（haploclone、diplosim 可開 branch）。

## 2026-12-13

### 12:52 開始
- branch `autoexp/20261213`，tag `autoexp-start-20261213`（起點 ef30eabf）。機器 112 核、負載約 9。
- bin：diplosim main d3e4d2c（c62f6ee9）、haploclone main 4f85f67（df081303），在 `/bip8_disk/boyu114/autoexp_20261213_data/bin/`。
- 刪檔：含 `rm -rf` 的 job 指令被安全檢查擋 → 中間檔不刪（每個 haploclone run 約 1 MB），收尾時列給使用者。
- 基線雜訊 job：`job run base -- bash -c 'bash autoexp/20261213/base/run.sh clean; bash autoexp/20261213/base/run.sh ont --noise-profile ont'`（調參組 120 單位 × clean／暫定 ont × seed 1 4 5）。
- 校準第一步（`calib/hg008_tn.py`，既有 HG008 每 HP 讀數表）：見意外 1、2。HG008 ClairS T/N 1+1 區：假／真 0.153；假 SNV 有分相 alt 的 466 個中 alt 跨兩 HP 92（20%）；VAF < 0.2 的假 SNV 104 個（有分相 alt 35 個，跨 HP 2）。
