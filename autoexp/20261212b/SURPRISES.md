# SURPRISES autoexp 20261212b

## 1. 模擬輸入含 0 條 alt read 的 SNV（2026-12-12 22:40，已處理：V1 量出基線多算約 4 棵，PROTOCOL 追加可偵測版）
- 原本以為：data_hp.tsv 的 SNV 全部分相、都看得到（README EDA 寫「全分相」）。
- 實際看到：snv_hp = NA 的 SNV 全是 alt 0（沒有任何 read 帶突變，無法分相）；s36 的小 clone（CCF 0.002）203 個 SNV 中 195 個 alt 0，s41 93／94，s42 157／194，s30 83／127。真實的 variant caller 不會報這些位點，haploclone 卻拿到它們，可能把「一群全 0 的 SNV」當成一個 clone → 低 CCF 的 clone 能「全對」可能是評估漏洞。
- 來源：`m2/detect.txt` 最後一欄；`/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s36/in/data_hp.tsv`。

## 2. 真參數下，群層級多數可辨識（2026-12-12 22:40，已處理：被意外 3 解釋：群可辨識，但逐 SNV 指派不行）
- 原本以為：SNV 很少或 CCF 很近的 clone 原理上分不出來（約 11 棵）。
- 實際看到：真 CCF 下「把最近兩群合併」的似然損失超過 BIC 懲罰（log 1000 = 6.9）的有 46／50；只有 s8（1 個 SNV）、s24、s28（16 個 SNV、CCF 差 0.08）、s39（CCF 差 0.03）分不出來。而推論分群錯了 15 棵、真值分群可救 13 棵。
- 來源：`m2/detect.txt`、`m1/score.txt`。

## 3. 分群失敗是逐 SNV 指派的極限，不是找群的問題（2026-12-12 22:50，處理中 → 主線 ③）
- 原本以為：預先分群少切或分錯，可以靠選群數、多起點、ρ 修正（M3）。
- 實際看到：M3 三個變體 0 改善；真參數逐 SNV MAP 指派的一對一也只有 37／50，失敗組和推論幾乎相同。
- 來源：`m3/score.txt`、`m2/oracle_assign.txt`。
