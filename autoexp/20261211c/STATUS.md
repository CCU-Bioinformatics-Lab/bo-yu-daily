# 現況（autoexp 20261211c，截止 12-12 13:00；更新 22:15）
- 主線答案（負面）：long read 的拷貝數「比較準」不會讓重建變好。模擬裡 long-read 與 short-read CN 的分群結果一樣；真實 CASTLE 5 株中，同一工具 short vs long 的 CN 差異（4.7%）不比 ONT vs HiFi 大。真正有差的是 SNV 的 HP（設計樹 100×：33 vs 17、22 vs 7／40）。
- 新方向（最有希望）：subclone 流失帶走祖先突變時，讀數直接看得出「誰是祖先」。群都對時，這個約束把樹形定下來（E2 20／20，haploclone 只有 3–6）；同讀數配對是第二個約束來源（相容樹形砍到 1／3–1／2）。正在做：和 haploclone 合併、接到資料分群。
- 修到一個 bug：外部分群器 EM 起點太少（3 個），常卡局部最佳；改 20 起點後重跑中。
- haploclone 新選項 `--precluster-segstate`（新 branch、預設關）已完成並通過比對；加倍時 haploclone 預設 0／80 → 38／80。
- diplosim SV 模擬完成（新 branch、預設關），還沒測效益。
- 正在跑：保留組深度曲線（short read 加深能不能追上 long read）、HP 增益 vs 每對 SNV 數的交叉點、分群失敗是搜尋還是資訊。
