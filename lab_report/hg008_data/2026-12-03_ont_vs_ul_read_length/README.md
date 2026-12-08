# HG008 ONT vs ONT ultra-long：同一段 400 kb 的真實 reads（2026-12-03）

**問題：** 一般 ONT 和 ONT ultra-long 的 read 長度差多少？給簡報第 4 頁畫 IGV 風格 read 堆疊。

**結論：** ultra-long 的 read 約長 3 倍。全基因體 N50：ONT 35,497 bp、ultra-long 118,692 bp（NIST FTP README，GRCh38）〔repo〕。這一段的中位長度 24,814 vs 47,902 bp，平均 23,727 vs 76,238 bp〔實測〕。

## 做法
- BAM：共用副本 `/big8_disk/yungjen114/data/HG008/ONT/HG008.bam`（63x 檔名，平均 45×）、`ONT_UL/HG008.bam`（54x 檔名，平均 39×）。都是 Liss lab 第 23 代 tumor。
- 區段：`chr1:10,000,000-10,400,000`（隨意選的一段，沒有挑過）。
- `samtools view -F 0x904 -q 20`（去掉 unmapped、secondary、supplementary；MAPQ ≥ 20）。參考上的起訖由 CIGAR 的 M/D/N/=/X 加總；read 長度＝SEQ 長度。
- 輸出 `reads_chr1_10.0-10.4Mb.tsv`：platform、read 名稱、起點、終點、read 長度。

## 結果（這一段）

| | reads | N50 | 中位長度 | 最長 |
|---|---|---|---|---|
| ONT | 1,168 | 37,689 | 24,814 | 109,590 |
| ONT ultra-long | 444 | 151,563 | 47,902 | 543,128 |

## 限制
- 和某一段重疊的 reads 偏長（越長越容易碰到這段），所以這段的 N50 比全基因體 N50 高。比長度以 README 的全基因體 N50 為準。
- 只有一段；沒有檢查這段的拷貝數。
