# HG008 參考樹可用材料（2026-12-02）

**目的：** 列出能用來建立或佐證 HG008 參考樹的資料，供週會選擇。參考樹是拿來對答案的，不是重建的輸入（bulk 是重建輸入，另列在最後）。

**判準：** 需求表「只用 long read；單細胞例外」；SNV-only 限制使用者 2026-12-02 取消，核型、拷貝數可當旁證（`CLAUDE.md`「研究範圍」）。

**來源：** NIST FTP `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/`（2026-12-02 列目錄、讀各 README）〔repo〕；本機 `/big8_disk/boyu114/benchmark_data/GIAB/HG008/`。

## 兩條培養路線（決定能和哪份 bulk 比）

```
HG008-T 病人腫瘤 → Liss lab 培養 ──p13 分出──┐
        │                                    └→ NIST 培養：p14、p19 挑單顆細胞 → 八株
        └→ Liss lab 繼續到 p23                      NIST bulk p21、p41、p100
             （共用副本的 ONT／PacBio bulk、119 顆單細胞）
```

## 材料總表

| # | 材料 | 路線／代數 | 平台 | 能提供什麼 | 狀態 | 需求表 |
|---|---|---|---|---|---|---|
| 1 | **八株選殖株**（2D6、2E6、3E4、SC14、SC24、SC28、SC6、SC9） | NIST p14／p19 | PacBio Revio，各株 41–67×（BAM 檔名的 X＝median diploid coverage；mean autosome 31–47×；2026-12-03 查 NIST FTP 各株 README） | 每株近似單一克隆；突變有無 → 分支；DeepSomatic SNV、PURPLE／CNVkit 拷貝數、Severus SV、HiPhase 分相 | **現行參考樹的來源**；本機只有分析結果（VCF 等），BAM 未下載 | 符合 |
| 2 | **119 顆單細胞**（Bioskryb PTA＋Ultima） | Liss p23 | 短讀長，單細胞 | 檢查節點；和 bulk 同批 | 已用來驗證節點；獨立建樹 11-26 取消 | 單細胞例外 |
| 3 | 八株核型（KaryoLogic，全部 8 株） | NIST，各株不同代 | 核型 | 大片段染色體變化，可佐證分支 | 未用；SNV-only 取消後可當旁證 | 旁證 |
| 4 | 八株拷貝數、SV（PURPLE、CNVkit、Severus） | 同 #1 | PacBio | 拷貝數／SV 的有無也能標分支，和 SNV 樹互相核對 | 本機已有，目前只用於排除 LOH | 符合 |
| 5 | 三株 CiFi（3E4、SC14、SC24） | NIST | PacBio（切段，HiFi 中位 10 kb） | 遠距離接觸 → 檢查分相方向 | 未下載 | 輔助 |
| 6 | 八株 Illumina WGS（BCM，附 DRAGEN 分析） | NIST，大多和 #1 同代（3E4 不同代） | 短讀長 | 換平台核對 SNV 和分支 | 未下載 | **不符**（短讀長），只能當對照 |
| 7 | MissionBio Tapestri | NIST p21 | 單細胞標靶 DNA＋全基因組 CNV | 單細胞層級的拷貝數；只有選定區域的 SNV | 未下載；README 已讀 | 單細胞例外 |
| 8 | MGH-Bioskryb resolveOME，59 顆 | NIST p21 | 單細胞 WGS＋RNA，低深度 | 和八株同路線的單細胞 | 未下載；README 已讀 | 單細胞例外 |
| 9 | KromaTiD dGH | NIST p21、p53 | 單細胞染色體影像 | 逐細胞的結構變化事件 | 未下載 | 旁證 |
| 10 | NIST somatic SNV v0.4、CNV v0.6 | Liss p23 bulk 組裝 | 組裝 | 高信心的主幹 SNV；分 HP 的拷貝數 | 本機已有（共用副本） | 符合 |

## 不是參考樹材料（重建輸入）

| 材料 | 路線／代數 | 用途 |
|---|---|---|
| ONT 63×、ONT-UL 54×（×2）、PacBio 116×、106×（檔名＝diploid 推算深度；平均深度 ONT 45×、ONT-UL 39×、PacBio 79×、72×，見 `docs/tumor_sample.md`） | Liss p23 | 單份 bulk 重建；同批重複定序，只能合併加深 |
| ONT 100× | Liss p2 | 早期一份 bulk |
| PacBio 43×、43×、51× | NIST p21、p41、p100 | 和八株同路線的 bulk；不同代 = 真正的多份樣本（只當上限參考） |

## 現況與缺口〔推論〕

- 現行參考樹 = #1（八株突變有無）＋#2 驗證節點。
- **同路線缺口：** 八株是 NIST 路線，119 顆單細胞和主要 bulk 是 Liss p23。#7、#8 是和八株同路線的單細胞，#3、#4 是八株本身的非 SNV 證據，都還沒用。
- 想讓「bulk 重建 vs 參考樹」同一條路線，有兩種配法：Liss p23 bulk 配 119 顆單細胞；或 NIST p21 bulk 配八株＋#7／#8。選哪一種帶到週會。
- 未確認：#7、#8 涵蓋多少 SNV、能否建樹；#3 每株的代數與八株定序的代數是否接近。
