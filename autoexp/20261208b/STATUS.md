# 現況（2026-12-08 23:16 更新）

- 重建（haploclone 預設預先分群，Rust branch `precluster-pairs`）：
  - bootstrap 選群數＋正確的零截斷 EM＋看拷貝數＋未分相 SNV 不擬合＋可選 beta-binomial（`--precluster-rho`）。
  - 模擬：5 clone 相容對 5/20、6/40（舊 3、2）；有 CNA 時 3 clone 從 0–1/20 救回 15–17/20。弱點：拷貝數錯（subclonal CNA）時大量多切。
  - **共現（新）**：群層級的 C4＋`--pair-pool`，5 clone 保留集群對關係錯誤 36 → 15 對（40 棵中 16 棵變好、2 棵變差）。
  - 真實 HG008／HCC1395：主幹在外部 ρ（germline 雜合位點約 0.009）下合成一群；HG008 有疑似 p23 subclone（約 0.53、0.21），HiFi 只部分支持。
- 模擬（diplosim branch `cooccur`）：恢復 read 共現；新增局部 cis 聚集（預設關）。原本的 CCF 間距、主幹 CCF＝1、樹形都和真實相符，不用改。
- 正在做：SNV 層級的 A1＋共現，看能不能找回 5 clone 的 clone 數（約 02:30 跑完）。
- 需要你決定：見 REVIEW（cis 聚集是否預設開、共現預設參數、git 裡 175 MB 暫存檔的清理、記憶更新）。
