# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|
| 1 | 12-15 15:54 | 真實 HG008 subclonal SNV 有同 read alt-alt 夥伴的比例和模擬相近 | ONT 只有 8.4%，模擬 14.7%（有任何夥伴的比例反而較高，47% vs 30%） | eda/read_stats.txt, eda/sim_stats.txt, eda/sub_vaf.txt | 已處理：8 株的 private SNV 84% 在 bulk VAF < 0.02（單細胞衍生株獨有，bulk 幾乎看不到），不是 read 結構差異。另一個訊號：HG008 bulk 可見的 subclonal（VAF 0.05–0.4）只有幾百個（shared_clean 約 1/3、shared_lost 約 1/3），模擬的 subclonal 有 92% 在 VAF 0.1–0.4 → 真實 bulk 幾乎是單一主幹，subclonal 密度遠低於模擬；配對類方法在 HG008 可用的 subclonal 配對會非常少 |
