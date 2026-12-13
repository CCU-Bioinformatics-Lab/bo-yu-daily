# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|
| 1 | 12-13 12:50 | 真實 caller 的假 SNV 很多、VAF 低（暫定每 100 個真 SNV 5 個、平均 VAF 0.1） | 有正常樣本的 ClairS 在 Google 5 株 benchmark 區內，VAF < 0.2 的假 SNV 只有真的 0.00–0.03%，假 SNV 多半 VAF ≈ 1；HG008（NIST）1+1 區假／真 0.15，假 SNV 中位 VAF 0.38，VAF < 0.2 的只有真的 2.4%；tumor-only（ClairS-TO）假／真 2.16、中位 VAF 0.56 | `eda/clairs_fp.txt`、`eda/hg008_fp.txt`、`calib/hg008_tn.txt` | 未處理 |
| 2 | 12-13 13:00 | 假 SNV 的 alt 會散在兩條 HP（暫定 75%） | HG008 1+1 區有分相 alt 的假 SNV 只有 20% 兩條 HP 都有 alt；VAF < 0.2 的假 SNV 只有 6%（2／35）；真 SNV 因錯標也有 12% 兩條都有（較少 alt 落在少數 HP：真 0.6%、假 2.9%） | `calib/hg008_tn.txt` | 未處理 |
| 3 | 12-13 12:48 | 開 PhyClone 離群模型（-l 0.01）會把假 SNV 判成離群 | 20 棵 pilot 和不開逐棵相同：0 個離群，1000 個假 SNV 全進 clone | `eda/pilot.sh`、資料 `/bip8_disk/boyu114/autoexp_20261213_data/pilot/` | 未處理 |
| 4 | 12-13 12:55 | 真實流程的 HP 過濾要由重建端做 | ClairS-TO 已內建 `MultiHap` 過濾（HG008 benchmark 區內 3239 個位點被它標掉） | `eda/hg008_fp.py` | 未處理 |
| 5 | 12-13 13:35 | 假 SNV 是散在各處、彼此獨立的定序錯誤（diplosim 也這樣產生） | HG008 的 658 個假 SNV 只來自約 42 個 100 kb 區（chr16:55.8 Mb 一處 222 個）；97% 在 10 kb 內有別的 PASS call（真 SNV 19%）；高 VAF、單一 HP 的假 SNV 附近生殖系雜合位點中位 181 個（真 24 → 20），像旁系同源序列錯比成一整段單倍型 | `explore/REPORT.md` | 未處理 |
| 6 | 12-13 13:35 | 能分辨假 SNV 的主要是 HP | HP 以外的訊號更強且和 HP 無關（|ρ| ≤ 0.14）：成簇 AUC 0.98、alt 落在 read 末端（位點群為單位 AUC 0.17）、alt read 錯配率（<0.2 層 0.148 vs 0.024）、正常樣本有少量 alt | `explore/REPORT.md` | 未處理 |
| 7 | 12-13 13:40 | 假 SNV 主要的傷害是自成一個多出來的低 CCF clone，濾掉一半就能救回不少樹 | 對 HP 最有利的模擬雜訊下，HP 過濾濾掉 56% 的假 SNV，整棵全對只 10 → 11／120（真值過濾上限 16）；留下的假 SNV 有 91% 混進真的 clone，只有 9% 自成一群 | `LOG.md` 13:33、資料 `/bip8_disk/boyu114/autoexp_20261213_data/tune/ont/` | 未處理 |
| 8 | 12-13 15:05 | HP 對假 SNV 的資訊只在「alt 是否跨兩條 HP」 | 從頭做的分類器只用 HP 欄位就濾掉 40–45% 假 SNV（區平均 62–67%，誤刪真 5%）；來源是「alt read 沒被分相」：VAF < 0.2 的假 SNV 未分相 alt 比例中位 1.0（平均 0.77），同層真 SNV 0.0（0.12，n = 10）；0.2–0.4 層 0.40 vs 0.21。diplosim 不模擬未分相 read，模擬端測不到 | `scratch/REPORT.md`、`LOG.md` 15:05 | 未處理（需使用者決定是否在 diplosim 加回未分相 read） |
