（子代理原文，SC3：scratch＋bootstrap LR 逐步選群數，2026-12-13；主代理未改寫）

**結論：SC3 沒達到預先登記的採用門檻。** 在 tune2（120 棵）上，整棵樹全對 SC3 33、基線 30，多 3 棵（贏 6 輸 3，McNemar p 0.51）。門檻要多 ≥4 棵且 p<0.05，兩項都沒過；「沒有任何 K 子集輸超過 2 棵」這項有過。
- 用 LRT 取代 BIC 後，群數對的樹從 scratch 的 44 回到 55（基線 54），scratch 低估群數的問題修好了。
- 但群數對了，全對只比 scratch 多 1 棵（33 對 32）。瓶頸仍是 VAF 本身分不開的 clone，和 C1、ident 的結論一致。

**tune2 L36 分 K（SC3 對基線多數決；括號內是 SC3 贏:輸）**
| K | 群數對 | 一對一 | 全對 | scratch（BIC）群數對／全對 |
|---|---|---|---|---|
| 3 | 35 / 34（1:0） | 28 / 28（1:1） | 23 / 23（3:3） | 29 / 23 |
| 4 | 17 / 17（1:1） | 14 / 12（2:0） | 10 / 7（3:0，p 0.25） | 14 / 9 |
| 5 | 3 / 3（1:1） | 0 / 0 | 0 / 0 | 1 / 0 |
| 全部 | 55 / 54（3:2，p 1） | 42 / 40（3:1） | 33 / 30（6:3，p 0.51） | 44 / 32 |

- 群數對的交叉計數：K=3 SC3 對基線錯 1（s3030），反之 0；K=4 1（s3049）／1（s3068）；K=5 1（s3087）／1（s3101）。
- SC3 推出的群數：真 K=3 → 2/3/4 群 4/35/1；真 K=4 → 2/3/4 群 3/20/17；真 K=5 → 2/3/4/5 群 2/17/18/3。多分只有 1/120，從沒選到 6 或 7 群。仍以分太少為主，是資料本身的限制。
- 全對的輸贏都在排樹，分群相同：K=3 贏 s3002、s3019、s3031，輸 s3006、s3027、s3040（多數和 SC2 一樣，是「很小的 clone 是兄弟還是子代」的平手）；K=4 贏 s3044、s3075、s3079。
- r1（50 棵 K=3，延續性檢查）：全對 SC3 34、基線 28（6:0，p 0.031），和 scratch 一樣。群數對 42 對 40，一對一 36 對 31。
- 執行時間：每棵約 110–135 秒 CPU（大部分是 bootstrap）。tune2 25 核牆鐘 754 秒。scratch 每棵約 8 秒。

**實作（`sc3/sc3.py`，凍結，md5 `8708477ea6a50cb7ef343e63de9e7557`；scratch_method.py 仍是 741c4cf4）**：選 K 從 K=1 開始，K→K+1 的 LR 由 K 模型參數 bootstrap 取 p（B=99，α=0.05，Kmax 7，RNG seed 20261213）。零截斷：零截斷二項混合，bootstrap 條件在 alt≥1。EM 起點：分位數、7 個隨機、K−1 解每群拆 ±0.02、±0.05。其餘 import／照抄 scratch。為速度改用按深度分組的充分統計量（抽查 5 棵和 scratch 差 < 1e-9）。調參組只跑一次、計分前凍結；hold、hold2 都沒碰。副作用：tune2 每棵也寫了 scratch_map.*。

**檔案**：`sc3/{sc3.py, run.sh, score_sc3.py}`；輸出 `<W>/sc3_map.{tsv,nwk}`；逐棵計分 `/bip8_disk/boyu114/autoexp_20261213b_data/tune2/{sc3,scratch}_score.txt`、`r1/{sc3,scratch}_score_sc3fmt.txt`
**重跑**：`AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run sc3_tune2_r1 -- bash -c "bash autoexp/20261213b/sc3/run.sh /bip8_disk/boyu114/autoexp_20261213b_data/tune2/L36 \$(seq 3001 3120); bash autoexp/20261213b/sc3/run.sh /bip8_disk/boyu114/autoexp_20261213b_data/r1/L36 <50 seeds>"`；`python3 autoexp/20261213b/sc3/score_sc3.py /bip8_disk/boyu114/autoexp_20261213b_data/tune2/L36 3001-3120 sc3`
