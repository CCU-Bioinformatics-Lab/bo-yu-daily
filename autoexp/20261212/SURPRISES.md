# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|
| 1 | 10:55 | 上一輪在 HCC1395 量到「甲基化分不出 clone」（位點層級的平均甲基化），以為甲基化對分群沒用 | HG008 真實 long read：支持 alt 的 read 本身的 5mC（整條 read 平均）比同位點、同 haplotype 的 ref read 高，E 支（SC14／SC28）PacBio +0.044、ONT +0.073，主幹 0.000；和 VAF 的相關 −0.07～−0.26。讀數層級的甲基化像是「細胞來源」標記 | `explore/REPORT.md` | 處理中：獨立驗證可重現（`verify_meth/REPORT.md`，等權 PacBio +0.031、ONT +0.048；兩平台、品質與區域虛無分布都排除），但逐 SNV 太弱、只能群層級用；T 的 0.000 是不同比較，要更正；D（E 的祖先支）也正 → 像可遺傳的 clone 甲基化水準 |
| 2 | 10:43 | 配額指派能把被吸走的小 clone 救回來 | 只有代入真 CCF 時有用（一對一 4→8／20）；真 K 下 EM 的解和真參數只差抽樣量級的似然（0.4–7），推論時一對一不升 | `LOG.md` 10:32–10:43 | 已處理：資訊極限，A、B 放棄 |
| 3 | 11:05 | clone 專屬 mutational signature 能補 VAF 以外的資訊，幫忙分開 CCF 接近的 clone | 用 TRACERx421 實測權重（主幹＝clonal 突變權重，subclone＝同腫瘤各區域的 subclonal 權重）模擬後加進分群：一對一 13 vs 13／80（4 格），打亂對照也一樣；同一腫瘤各區域的 subclonal 權重彼此很接近，signature 只分得出主幹 vs subclone | `LOG.md` S1、`addsig.py` | 已處理：放棄（條件改變可重試） |
| 4 | 11:05 | HG008 上 alt read 的甲基化平移是 clone 專屬，能分開 VAF 接近的 clone | VAF 接近的兩對（A vs 主幹、E vs 祖先支 D）用 Δmeth 都分不開（AUC 0.48–0.52，打亂界 0.56–0.65）；只有 subclone vs 主幹分得開（0.62–0.66），而這兩者 VAF 本來就差很多。E 和 D 的平移幾乎一樣（0.019 vs 0.016）→ 平移像是在某個祖先發生後整支繼承 | `LOG.md` X1、`/bip8_disk/boyu114/autoexp_20261212_data/explore/out/hap_sites_*.tsv` | 未處理 |
