# LOG autoexp 20261212b

## 2026-12-12 22:11 開場
- 使用者：截止 2026-12-13 12:00，目標照提案。
- EDA：`eda/classify.txt`（22 棵失敗重新分類）、`eda/noise.txt`（haploclone seed 1／2／3：全對 28／25／26）。
- 主流探測 `iid/REPORT.md`：A 取樣器內聯合分群 2／5、B 甲基化標記 2／5、C 更多配對 1／5。
- 凍結：score.py、noise_score.py、調參組輸入、bin 設為唯讀。branch `autoexp/20261212b`、tag `autoexp-start-20261212b`（從 `autoexp/20261212` 的 a5c1b9d1）。
- 雜訊 job：`job run noise -- bash autoexp/20261212b/eda/noise.sh`。
