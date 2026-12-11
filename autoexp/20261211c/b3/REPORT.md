（子代理 B3 報告：結論、表格與限制照原文；實作細節節錄。檔案：/bip8_disk/boyu114/autoexp_20261211c_data/svcn/）

## 結論
在 R_501..R_520（100x、purity 0.9），單一 SV 斷點的 CCF 認 clone 比現行 phi 規則差：(b) SV 斷點 0.706；(a) phi 用讀數估 0.950；(a) phi 用真值 1.000。原因：一個斷點只有約 100 條 read，CCF 誤差標準差 0.081；phi 是整段（約 50 個 SNV）的 HP 深度合起來估，標準差 0.018。要追平，每個事件約需 20 個斷點。SV 若有用，應在「同一條 read 上 SV 和 SNV 一起出現」的身分連結，而不是它的 VAF/CCF；這次的旗標沒有產生這類 read。

## 1. diplosim 新旗標（已完成）
- 分支 sv-cn-20261211c，commit 1358d2e（從 sv-20261211c 2de33af）；沒有 push 或 merge。
- 旗標 --sv-cn-events，預設關閉，只能配 --design：每個非 trunk clone 的 event 列加 1 個 BND 斷點，屬於該事件的 clone，子代也帶；放在事件的 HP 上（*_A → HP1，*_B → HP2，gain_both → HP1）；位置在事件最前面 locus 的前一格；帶斷點的細胞各 1 個 junction copy；讀數同 --n-sv（亂數串流 9）。
- 輸出另寫 <name>_sv_cn.tsv（含 EVENT_ID、EVENT、EVENT_CLONE、N_POSITIONS、SEG_START、SEG_END）；_info.tsv 多一列 sv_cn_events。
- 驗證：不加旗標 4 組參數 × 2 seed 與 diplosim_sv 逐位元相同；新增 1 測試，cargo test 37 全過；DECISIONS.md 加一列。執行檔 /bip8_disk/boyu114/autoexp_20261211c_data/bin/diplosim_svcn。

## 2. 快速評估（20 design × 5 seed；次克隆移除事件 180 個，來自 18 個 design）
| 方法 | 認對比例 |
|---|---|
| (a) 真值 phi，最近 clone CCF，差距 ≤ 0.1 | 180/180 = 1.000 |
| (a') 用 segment 內 SNV 的 HP1/HP2 深度比估 phi | 171/180 = 0.950 |
| (b) SV 斷點 CCF＝VAF ×（p × CN ＋ 2(1−p)）/ p | 127/180 = 0.706 |
- 模稜兩可（另一 clone 的 CCF 也在 phi 的 0.05 內）：真值 phi 15/180；估計 phi 28/180；在這 28 個裡 (a') 對 21、(b) 對 19，SV 沒幫忙解開。
- 其他 clone CCF 最近差 ≤ 0.1 的 120 個：a' 0.925，b 0.642；> 0.1 的 60 個：a' 1.000，b 0.833。
- 真值 phi 必定 100% 對是模擬器性質（每位置只有一個 CN 事件）。這 18 個 design 沒有兩個 clone CCF 完全相同（最小差 0.01）。

## 限制
每個事件只 1 個斷點（真實刪除常有 2 個，SD 約 0.058，仍是 phi 估計的 3 倍）；斷點沒有偵測偏差；斷點處拷貝數用「沒有事件的位置」的值；新斷點不寫 SV–SNV 同 read 計數（下一步）。
