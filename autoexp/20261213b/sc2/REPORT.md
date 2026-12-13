（子代理原文，SC2：haploclone 的群＋scratch 的列舉選樹與 ICM，2026-12-13；主代理未改寫）

**結論：** SC2 在新的混合 K 調參組 tune2 上和基線打平。整棵樹全對（3 個 base 跑法多數決）SC2 31/120，基線 30/120，贏 4 棵、輸 3 棵，p = 1。SC2 直接沿用 haploclone 的分群，所以群數對、一對一兩項和基線完全相同。在舊的 r1 組（50 棵，全是 K=3）上 SC2 33 對基線 28，贏 5 輸 0，p 0.062，但這個增益在 tune2 的 K=3 子集沒有重現（23 對 23，2:2）。目前看不出值得拿去保留組的理由。

**tune2 分 K（L36，ε=0；SC2 對基線）：**
| K | 群數對 | 一對一 | 全對（贏:輸，p） |
|---|---|---|---|
| 3 | 34 / 34 | 28 / 28 | 23 / 23（2:2，p 1） |
| 4 | 17 / 17 | 12 / 12 | 8 / 7（2:1，p 1） |
| 5 | 3 / 3 | 0 / 0 | 0 / 0 |
| 全部 | 54 / 54 | 40 / 40 | 31 / 30（4:3，p 1） |

- **ε = 0.026：** 全對 29 / 30（3:4）、一對一 39。tune2 模擬時沒有加配對讀錯，所以這只算「模型設定錯了也不太掉」的檢查，不是讀錯壓力測試。
- **瓶頸在分群，不在排樹：** K=4／5 的一對一只有 12/40 和 0/40，全對不可能超過一對一。K=4 一對一正確的 12 棵裡，SC2 排對 8 棵。
- **K=3 的輸贏是排樹，分群相同：** s3002、s3031 贏，s3006、s3027 輸，四棵都是「很小的 clone（CCF 0.004–0.06）是兄弟還是子代」。這四棵的配對裡，小群的 alt 幾乎沒和大群的 SNV 出現在同一條 read 上：s3006、s3027 的兄弟和鏈狀分數差 < 0.01，等於資料無法區分，最後取兄弟。
- **K=4 的輸贏：** s3044、s3079 贏；s3076 輸，原因是 ICM 移動了 4 個 SNV、改變了排樹。

**實作與正確性檢查**（`sc2/sc2.py`）：分群讀 `W/<base_arm>_map.tsv`，haploclone 的樹不看。主幹 = 網格最大似然 CCF 最高的群，固定為 1 並當根。列舉全部有根樹；分數 = sum rule 約束的 SNV 似然 ＋ 配對多項似然；平手取鏈狀邊較少的樹；之後跑 ICM。配對似然支援 `--eps`（ε=0 時和 scratch 的 `pair_ll` 一致，已驗證）。拿 scratch 自己的分群跑 SC2，全對 34/34，和 scratch 完全相同。sum rule 容不下的群實際上不會發生。另外：輸入裡沒有 SNV 的群丟掉；map 裡缺的 SNV 指派給似然最高的群；ICM 不允許把群移空。

**md5：** sc2.py `b0263671f41ea490d93a472870759595`；scratch_method.py 仍是 741c4cf4。沒碰 hold／hold2。

**檔案：** `sc2/sc2.py`、`run.sh`、`score_sc2.py`；tune2 逐棵結果 `/bip8_disk/boyu114/autoexp_20261213b_data/tune2/sc2_score.txt`、`sc2e_score.txt`；r1 執行輸出 `/bip8_disk/boyu114/autoexp_20261213b_data/r1_sc2_run.txt`。
**重跑**：`AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run sc2_tune2 -- bash -c "bash autoexp/20261213b/sc2/run.sh /bip8_disk/boyu114/autoexp_20261213b_data/tune2/L36 3001 3120; bash autoexp/20261213b/sc2/run.sh /bip8_disk/boyu114/autoexp_20261213b_data/tune2/L36 3001 3120 0.026"`；`python3 autoexp/20261213b/sc2/score_sc2.py /bip8_disk/boyu114/autoexp_20261213b_data/tune2/L36 3001-3120 [_e0.026]`
