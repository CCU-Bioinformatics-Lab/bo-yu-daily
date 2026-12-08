# 現況（2026-12-08 20:35 更新）

- haploclone 預設分群（Rust，branch `precluster-od`）這輪加了：bootstrap 選群數、正確的零截斷 EM、看拷貝數、沒分相的 SNV 不擬合、可選的 beta-binomial（處理真實資料的位點雜訊）。
- 模擬（新評分）：5 clone 調參 5/20、保留 6/40（舊 BIC 3、2）；3 clone 19/20、18/20。有 CNA 時看拷貝數把 3 clone 從 0–1/20 救回 15–17/20。
- 真實 HG008 ONT bulk：主幹（含 A）一群，另有 p23 培養自己的兩個 subclone（hVAF 約 0.53、約 0.21；大多是 8 株參考樹沒有的 SNV），E、D 的 SNV 在 0.21 群。
- 模擬器：獨立驗證後，CCF 間距、主幹 CCF＝1 都不用改；樹形在 6、7 clone 接近真實；subclone SNV 分配略不均（差 0.07，不改）。
- 新證據（要你決定）：兩株細胞株中 1 kb 內的 SNV 98%／89% 在同一條 HP、VAF 相同 → 真實有局部 cis 聚集，也是 read 共現的資訊來源。
- 正在做：確認新版在模擬資料上沒有退步。
