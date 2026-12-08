# 現況（2026-12-08 19:25 更新）

- 5 clone 重建（新評分：clone 數對＋真值樹形在相容集合內）：
  haploclone 預設分群改成 bootstrap 檢定，並修好 EM 的一個錯誤（沒考慮零截斷）。
  5 clone：調參 20 棵中 5 棵對、保留 40 棵中 6 棵對（舊 BIC：3、2）。3 clone：19/20、18/20（舊：16、19）。
  換更多亂數起點沒有再提升。分群每棵樹約 8 秒（Rust，多執行緒）。
- 模擬器逼真度：
  1. 總 VAF：用 LOH 位點量出的 purity（HG008 0.987、HCC1395 0.962）後，兩株都「像」。
  2. clone CCF 間距：真實（TRACERx）比 diplosim 擠；`--clone-alpha 0.3` 對得上 LUAD 與保留的 LUSC。
  3. 樹形：diplosim 原本的拓樸在 6、7 clone 已接近 TRACERx；新加的隨機遞迴樹反而較差，不採用。
- 正在做：第二次外圈，決定下一個方向。
- 需要你決定：最後會整理在 REVIEW（是否加回 read 共現、`--clone-alpha` 是否設為預設、評分是否改成可偵測 clone）。
