# 意外

## 1. 隨機模擬從不讓 subclone 流失帶走祖先突變（已處理：加 mutation loss 格與片段層級隨機設計 RD，LOG T1、RD）
- 原本以為：20261211／20261211b 的隨機樹格裡，subclone 的 loss／cnLOH 有時會落在祖先 SNV 所在的 HP 上（真實腫瘤常見，例如 LOH 帶走主幹突變）。
- 實際看到：預設 `--prop-mutloss-positions 0`（照 CONIPHER），移除事件只落在另一條 HP。所以隨機格裡「祖先約束」一個都沒有；設計樹 E2、E3、E5 才有。過去所有隨機格的 HP 優勢，都不含這種訊號。
- 來源：`t1_order.tsv`、`t1_ml*.tsv`，LOG T1；`diplosim/DECISIONS.md` 2026-10-29 列（mutation loss 參數待決）。

## 2. 真實資料中 short read 與 long read 的拷貝數準確度幾乎一樣（已處理：主線判為負面結果，M1 與 X1 一致）
- 原本以為：long read 分相後的拷貝數（尤其等位身分、subclone 片段）會比 short read 準，這是主線的前提。
- 實際看到：同一工具 PURPLE short vs long 不一致 4.7%，ONT vs HiFi 6.6%；主要 HP 方向由分相 VCF 決定，與定序平台無關。誤差主要來自工具與倍性解（22% 的執行錯）。
- 來源：`x1/REPORT.md`、`/bip8_disk/boyu114/autoexp_20261211c_data/x1/out/`。

## 3. mclust7/8/9 的 EM 常卡在局部最佳（已處理：20 起點＋巢狀後殘留搜尋失敗 ≤ 2／80，D3；`d3/REPORT.md`）
- 原本以為：mclust8／9 的 BIC 選群數反映資料（上一輪的主要外部分群器，結論都靠它）。
- 實際看到：randml 100× p0.7 s104（真 CCF 1.0、0.82、0.57）：3 個隨機起點時 K=3 的 log-lik（−3747）比 K=2（−3190）還差 → 選 K=2；20 個起點時 K=3 ll −3142 → 選對。不帶 context 的審查（redteam1）發現 randml 的 HP 路徑群數少於真數 30–34／40，主因就是這個。
- 影響：上一輪 mclust7／8／9 的所有數字可能低估。修正版 `mclust8s.py`、`mclust9s.py`（20 起點＋由 K−1 解巢狀起點，ll 隨 K 不降）。
- 來源：LOG 本條、`redteam1/REPORT.md`。

## 4. 隨機模式的拷貝移除事件和 SNV 的 HP 綁在一起（已處理：改用 gen_design.py 片段層級隨機設計 RD；模擬器本身未改）
- 原本以為：subclone 流失片段裡的祖先 SNV，約一半在被移除的 HP、一半在保留的 HP（真實腫瘤，片段層級事件）。
- 實際看到：diplosim 隨機模式的事件是逐位置的（CONIPHER）。一般流失只落在 SNV 的另一條 HP；mutation loss 一定落在 SNV 那條 HP。randml 每對 82–87% SNV 在被移除的 HP（設計樹 33–58%）。HP 在這種組成下價值較低（k* 1.2–1.7 vs 設計樹 2.2–3.6），所以隨機格低估 HP。
- 來源：`outer_1/D1_PROBE.md`；T1 的事件表檢查（LOG T1）；`diplosim/DECISIONS.md` 2026-10-29／10-30 列。

## 5. subclone 增加（E1）時 PyClone-VI 勝過所有片段狀態分群器（部分處理：差在指派不在群數；T7 PyClone-VI＋HP 只在 E1 好；機制未解）
- 原本以為：片段狀態分群（mclust8s／9s，含 HP）至少和 PyClone-VI 一樣好（其他情境都是）。
- 實際看到：E1 100× 一對一 PyClone-VI 29／40，真值 CN＋HP 15、LR-CN＋HP 9、無 HP 2–4。
- 猜測：mclust8 的「subclone 多重性限 1（被增加的狀態內才可到 2）」在 subclone 增加時設錯（增加 clone 自己的 SNV 在增加前 m＝2）。
- 來源：`m1s_summ.tsv`、LOG 本條。

## 6. 10% SNV 未分相反而在 E3 分群較好（已處理：EM 搜尋問題；全分相用 100 起點 14／20 ≥ 未分相 12／19，LOG s6）
- 原本以為：未分相只會降低 HP 路徑的分群（20261211：50% 隨機未分相時優勢消失）。
- 實際看到：保留組 E3（兄弟 clone 各自 cnLOH）60×／100× 一對一 U8s 24／32 vs 全分相 L8s 7／23；E2 在 200–300× 則 U8s 較差（36／30 vs 40）。
- 來源：`m2b_summ.tsv`、LOG M2b。

## 7. 真實資料的互斥型配對偽陽性來自模擬沒有的錯誤（已處理：加過濾後 0／1154）
- 原本以為：互斥型（sib）配對只會因讀數錯誤與拷貝數增加而誤報（模擬）。
- 實際看到：HG008 不加過濾時同節點 sib 78／978、235／960；來源是相鄰 1–7 bp 的假 SNV（STR／indel 錯位）、segdup 錯配、不同 HP 的反式配對。四個過濾（同 HP、HP 拷貝數 1、距離 > 10 bp、不在難區）後 0／601、0／553。
- 意義：真實流程必須加這四個過濾；模擬沒有 STR／segdup，這兩類偽陽性只能在真實資料處理。
- 來源：`x2/REPORT.md`。
