# 現況（2026-12-08 18:12 更新）

- 5 clone 重建：分群的群數改用 bootstrap 檢定決定（比 BIC 寬一點但有校準）。沒看過的 40 棵 5-clone 樹，群數達到「已知答案時的理論上限」從 13 棵升到 17 棵。
  再往上已經沒空間：不知道每個 SNV 屬於哪個 clone 時，bootstrap 已接近資訊上限。要再進步需要新資訊（更深的定序、多個 sample、同一條 read 上的 SNV 共現）。
- 模擬器逼真度：
  1. 真實腫瘤（TRACERx）的 clone CCF 比 diplosim 更擠；diplosim 加 `--clone-alpha`，α＝0.3 時和 LUAD、LUSC 都對得上（預設仍是 1）。
  2. HG008、HCC1395 的總 VAF 分布：用 LOH 位點量出的 purity（0.987、0.962）後兩株都達到「像」。
  3. 用接近真實的 CCF 間距時，40 棵 5-clone 樹只有 7 棵理論上分得出 5 群，所以目標應該改成「找回可偵測的 clone」。
- 正在做：獨立驗證 bootstrap 結果；接著把 bootstrap 選群法寫進 haploclone。
- 需要你決定：見之後的 REVIEW（評分是否改成可偵測 clone、是否重新加入 read 共現）。
