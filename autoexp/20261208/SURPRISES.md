# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|
| 1 | 12-08 16:40 | 用 HP 的 VAF 做 binomial mixture，群數只會因 CCF 太接近而少切 | 4/20 棵多切出一個 CCF≈0 的群，裡面全是自己 HP 上 alt＝0 的 SNV（真實資料中 caller 不會叫出這種 SNV） | `autoexp/20261208/precluster_v1_tune.txt` | 已處理：擬合時排除 alt＝0（零截斷），4 棵中 3 棵修好（`run_v2/precluster.txt`） |
| 2 | 12-08 16:45 | 預先分群後樹形隨 seed 跳，是取樣不夠 | 取樣加長 10 倍（-n 30000、8 chains），兩 seed 樹形一致的樹仍是 17/20；同樣 3 棵不一致 | `run_v2/score/per_run.tsv`、`run_v3/score/per_run.tsv` | 已處理：clone 數對的 run 中，只有直線可行時樹形 20/20 對；兩者都可行時 44 次中 37 次選直線（LOG 16:51 試探 A） |
| 3 | 12-08 16:45 | 各 clone 的 hVAF 在模擬中符合 binomial，BIC 不會多切 | 樹 1（0.17 clone，406 SNV，離散度 1.02）和保留集樹 118 仍被切成兩群（例如 0.21／0.10） | `run_v3/score/per_run.tsv`、`run_v3_holdout/score/per_run.tsv` | 未處理 |
| 4 | 12-08 16:50 | 預先分群後 haploclone 對分支樹的判斷和 A1 差不多（A1 2/16 次對） | 分支樹在調參集 2/16 次、保留集 0/8 次對；保留集 4 棵分支樹全排成直線 | `run_v3_holdout/score/summary.tsv` | 已處理：分支樹全屬於兩種樹形都可行的情況，haploclone 在這類情況 84% 選直線（同上） |
| 5 | 12-08 17:01 | purity 0.97 會同時補上兩株真實 VAF 0.85–0.95 的肩 | HCC1395 補上（KS 0.156 → 0.063）；HG008 肩做出來但過量（模擬 12.4% vs 真實 5.3%），VAF ≥ 0.95 反而太少（12.7% vs 21.4%）：HG008 有一部分主幹 SNV 真的在 VAF≈1，另一部分在 0.9 附近，單一 purity 解釋不了 | `/bip8_disk/boyu114/autoexp_20261208_holdout/vaf_p097/compare.tsv`、`vaf_p100/compare.tsv` | 已解釋（20261208b 嘗試 5、verify_2）：0.9 層是 LOH 區約 2.5% ref read 的二項抽樣，ref read 多和 alt 在同一條 HP → read 層級雜訊，不是 purity 或亞克隆 |
| 6 | 12-08 17:06 | 3 clone 時預先分群的 clone 數接近 A1，5 clone 也會差不多 | 5 clone 時群數對只有 3/20；即使把 CCF 差 < 0.1 的真值 clone 視為一群，也只有 9/20 對，多數少切 1 群 | `autoexp/20261208/run_5clone_pre/precluster.txt` | 已處理：A1 在同 20 棵 clone 數對 0/20（預先分群 3/20），預先分群群數 ≥ A1 的 19/20 棵；少切是兩者共同的資訊極限（LOG 17:40） |
| 7 | 12-08 17:15 | haploclone 偏好直線來自樹 prior（multiplicity 項） | cluster-file 模式下直線與分支的 log_prior 完全相同；取樣比例 50/50 且和真值無關；但最高 log_p 直線高約 0.65，MAP 因此偏直線 | `autoexp/20261208/run_v7_*/run_s*_h*/trees.tsv`、`iterations.tsv` | 已處理：偏好來自 MAP 取最高 log_p，不是 prior（LOG 嘗試 13） |
