# 意外

## 1. 隨機模擬從不讓 subclone 流失帶走祖先突變（處理中）
- 原本以為：20261211／20261211b 的隨機樹格裡，subclone 的 loss／cnLOH 有時會落在祖先 SNV 所在的 HP 上（真實腫瘤常見，例如 LOH 帶走主幹突變）。
- 實際看到：預設 `--prop-mutloss-positions 0`（照 CONIPHER），移除事件只落在另一條 HP。所以隨機格裡「祖先約束」一個都沒有；設計樹 E2、E3、E5 才有。過去所有隨機格的 HP 優勢，都不含這種訊號。
- 來源：`t1_order.tsv`、`t1_ml*.tsv`，LOG T1；`diplosim/DECISIONS.md` 2026-10-29 列（mutation loss 參數待決）。

## 2. 真實資料中 short read 與 long read 的拷貝數準確度幾乎一樣（處理中）
- 原本以為：long read 分相後的拷貝數（尤其等位身分、subclone 片段）會比 short read 準，這是主線的前提。
- 實際看到：同一工具 PURPLE short vs long 不一致 4.7%，ONT vs HiFi 6.6%；主要 HP 方向由分相 VCF 決定，與定序平台無關。誤差主要來自工具與倍性解（22% 的執行錯）。
- 來源：`x1/REPORT.md`、`/bip8_disk/boyu114/autoexp_20261211c_data/x1/out/`。
