# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|

## 1. 真實 SNV 成簇，多 SNV read 比均勻多約 4 倍（開場 EDA）
- 原本以為：每 Mb 5.3 個 SNV、ONT 36 kb → 每條 read 平均約 0.19 個，≥ 3 個 SNV 的 read 幾乎沒有（我向使用者這樣說過）。
- 實際看到：HG008 NIST benchmark 9,810 個 SNV，SNV–read 出現次數在 ≥ 3 SNV read 上：ONT 6.5%、PacBio 4.6%、**ONT-UL（中位 111 kb）21%**；均勻 Poisson 預期 ONT 約 1.6%。≥ 6 SNV 的 read 也有 1–2 千條（可能成簇區或比對假象）。
- 來源：`eda/multi_ONT.txt`、`multi_PacBio.txt`、`multi_ONT_UL.txt`。
- 處理狀態：未處理（探索線：成簇是真突變還是假象、連到同 clone 還是不同分枝）。
