# 讀數配對能覆蓋多少被併的 clone 對（2026-12-12，收尾後追加）
- 重產這輪基線格（seed 1001–1220 三組 × 100／40× × 純度 0.7／0.9 = 240 棵；diplosim 0260625，讀長 20 kb、5 SNV/Mb），分群用 Q8；被併對數 353 與 U1 相同（重現成功）。
- 重跑：`bash run.sh`（中間檔在 /bip8_disk/boyu114/pairs_cov_20261212_data）；`python3 cov.py`。結果 `summary.txt`、逐對 `merged_pairs.tsv`。
- 「分離讀數」＝同一條 read 只帶兩個 SNV 中的一個（n10＋n01 > 0）；在單拷貝 HP 上，兩者若是同一 clone 就不會出現。
