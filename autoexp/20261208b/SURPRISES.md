# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|
| 1 | 12-08 17:59 | diplosim 的 clone CCF 比真實腫瘤擠，所以 5 clone 才分不開 | 真實（TRACERx 單一區域）相鄰 cluster CCF 差 < 0.05 的比例 0.32–0.43，diplosim 只有 0.15；真實單一 sample 的 clone 更擠 | `autoexp/20261208b/LOG.md` 嘗試 2；TRACERx `cluster_ccf_region.tsv` | 已撤回（verify_2）：TRACERx 同一區有多個 CCF≥0.95 的 cluster，併成一個主幹後真實比例 0.16–0.18，和 diplosim α＝1（0.16）相同 |
| 2 | 12-08 18:06 | 換更好的選群法後，5 clone 還有很大改進空間（相對已知歸屬上限少切 10/20） | 用真值參數、未知歸屬的混合似然當上限時，bootstrap 已有 17/20 達到；剩下的差距是「不知道歸屬」的固有代價 | `autoexp/20261208b/LOG.md` 嘗試 3 | 已撤回（verify_1）：mixture oracle 不是上限，結果隨門檻改變；部分差距來自 EM 的 M 步沒考慮零截斷 |
| 3 | 12-08 19:23 | diplosim 的 CONIPHER 拓樸整體比真實樹深 | 只有 TRACERx 5 clone 的 30 棵偏淺；6、7 clone 的深度與葉子數和 CONIPHER 接近（7 clone 深度 TVD 0.048），遞迴樹反而差 | `autoexp/20261208b/LOG.md` 嘗試 11、12 | 部分處理：5 clone 的差異不是 30 棵的抽樣誤差（p < 0.001）；6、7 clone 接近 → 交使用者 |
| 4 | 12-08 19:26 | 每個 subclone 的 SNV 數，diplosim 和真實差不多 | diplosim 中 15% 的 subclone 只有不到 5% 的 subclonal SNV，TRACERx 只有 6%；diplosim 的分配更不均 | `autoexp/20261208b/LOG.md` 嘗試 16 | 已處理（嘗試 25）：套偵測下限（≥ 5 SNV）後差距 0.073，仍在但 < 0.1；不改模擬器 |
| 5 | 12-08 19:44 | 真實 SNV 平均間距大，同一條 read 上很少有兩個 SNV | HG008 去掉熱點後仍有 26% 的 SNV 在 20 kb 內有另一個 SNV（2,044 對，均勻預期約 447 對）；另有約三分之一 SNV 擠在著絲點旁／片段重複熱點，疑似假陽性 | `autoexp/20261208b/LOG.md` 嘗試 17 | 部分處理（嘗試 24）：1 kb 內配對 98%（HG008）、89%（HCC1395）同 HP、VAF 幾乎相同 → 真實的 cis 聚集，不是假陽性；是否模擬交給使用者 |
| 6 | 12-08 19:49 | HG008 LOH 區體細胞 SNV 約 2.5% 的 ref read 是定序錯誤或正常細胞 | germline 同型 alt 位點的 ref 只有 0.2%，失去的 HP 上幾乎沒有 ref → 不是錯誤也不是正常細胞；推論約 2.5% 的細胞有 LOH 但沒有這些 SNV（SNV 晚於 LOH，在約 97.5% 細胞的主要 clone） | `/tmp/claude-1024/s/307346713777/scratchpad/hg008_homalt.tsv`；LOG 嘗試 20 | 已處理（嘗試 21–23）：germline 同型位點也過度分散（1.64），單細胞中 ref 高的主幹 SNV 偵測率只低 2–4%；主幹 CCF 差異很小，diplosim 主幹 CCF＝1 不必改 |
| 7 | 12-08 20:17 | HG008 類 CNA（gain 少）時，分群看不看拷貝數差別很小 | 不看拷貝數時 3 clone 20 棵有 19 棵多切；CN-LOH 讓同一 clone 的 SNV 分成 m＝1／m＝2 兩種 hVAF；看拷貝數後 17/20 對 | `autoexp/20261208b/run_cn_*` | 已處理：預設改為看拷貝數 |
| 8 | 12-08 20:22 | HG008 真實資料會分出 main、A、D、E 對應的幾群 | 主幹被切成 hVAF 0.99／0.97 兩群；A 的 SNV 和主幹在一起；0.20 群大多是 8 株集外的 SNV（p23 自己的 subclone）；0.49 群有 465 個主幹 SNV（疑似拷貝數或分相錯） | `/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/run1.precluster.tsv` | 部分處理：0.49 假群是未分相 SNV 的程式錯誤（已修）；主幹切兩群是位點雜訊（beta-binomial 可合併）；p23 subclone 有 HiFi 部分支持，但群數取決於 ρ（verify_3） |
| 9 | 12-08 22:01 | 看拷貝數的分群對 subclonal CNA 也大致穩健 | 一半 CNA 是 subclonal、拷貝數只給整數時，3 clone 只有 3/20 對、17 棵多切 | `autoexp/20261208b/run_subcn_*` | 部分處理：一半來自轉檔 int() 截斷小數拷貝數（四捨五入後 3 clone 3 → 9/20）；其餘需要支援 subclonal 拷貝數（嘗試 42、43） |
