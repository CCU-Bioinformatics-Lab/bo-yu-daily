# 現況（autoexp 20261211c，截止 12-12 13:00）
- 主線（short read vs long read 的拷貝數準確度 → 重建）：模擬的 CN caller 已完成。LR 估對約 96–100% 的 SNV 所在片段，SR 約 89–96%。但重建結果目前差不多：「有沒有 HP」比「CN 從哪來」影響大。全格還在跑。
- 新線索：subclone 流失帶走祖先突變時，讀數能看出「哪個 clone 是祖先」。真值上界：樹形歧義約減半，唯一樹形 5 → 10／20。隨機模擬預設不會產生這種事件（已加 mutation loss 格）。正在用資料（不是真值）測試。
- haploclone 移植 mclust8：子代理進行中。
- diplosim SV 模擬：完成（新 branch，預設關），下一步測 SV 有沒有用。
- 真實 CASTLE short/long CN 比較：子代理進行中。
