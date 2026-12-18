（子代理原文，評估指標的 read 重抽雜訊，2026-12-14；主代理未改寫）

## 結論

只換 reads（同一棵樹、同一批 SNV）時，評估分數的雜訊不小。compat 差 3 棵樹落在雜訊內。

- **單一方法：** 在 120 棵樹上，compat 與 K 對的總數在重抽 reads 之間的 SD 約 3–5 棵。exact 的 SD 約 2 棵。
- **成對差（A7g − SC7）：** compat 總數的 SD 約 5.5 棵（逐樹變異加總估計）。差 3 棵只有約 0.5 SD。exact 差 3 棵約 1 SD，同樣不顯著。
- **A7g 對 SC7 的 exact 優勢穩固：** 三次抽樣分別是 +19、+18、+23，約 7 SD。
- **A7g 的 compat 優勢偏弱：** 三次分別是 +12、+14、+9，約 2 SD。這個優勢全部來自 K=3。K=5 時 A7g 三次都比 SC7 差（compat −7、−3、−11；K 對 −11、−10、−17）。

## Step 1：diplosim `--read-seed`

- 新 worktree `/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_rs`，branch `readseed-20261214`，commit `06d05a7`（從 0368d4b 開），已寫進 DECISIONS.md 第 2026-12-14e 列。沒有 merge、沒有 push、沒有加 co-author 行。
- **怎麼做到 SNV 位置不變：** 主 RNG 先照原本方式抽一次 depth、alt、HP split，結果丟掉。這樣後面抽的 SNV 位置和不設這個 flag 時完全一樣。接著用 S 重抽這些計數。
- **SV 也一樣：** stream 10 先照舊抽再丟掉，所以 SV 的位置與 genotype 不變；再用 S 的 stream 10 重抽 SV 的 depth、support、HP。
- **改用 S 的 stream：** 讀錯 7、mis-tag 與 artefact 6、pairs 1/5/8、SV pairs 11–13、explicit reads 14–19。
- **仍用 `--seed` 的部分：** 樹、clone 比例、SNV 與 SV 位置、HP、genotype、cis 3/4、copy-tree 的 pair_uniform。
- **輸出：** `_info.tsv` 只在設了這個 flag 時多一列 `read_seed`。
- **一個要注意的地方：** `--read-seed` 等於 `--seed` 時，full mode 的 reads 會和不設時一樣，因為用的是同一條 stream。這次 noise run 用的 read seed 1、2 不會撞到 tuning seed 3001–3120。

**測試結果：**
- 不設 `--read-seed`、跑 3 個 seed（3001、3045、3090）：兩組參數（這次 noise run 的參數，以及含 `--n-sv` 的預設參數）都和 `bin/diplosim_sd` 逐位元相同。
- 用 diplosim_rs、不設 flag 重跑 s3001，和現有的 `tune/ontsdf/s3001/work/sim` 完全相同。
- 設了 `--read-seed` 後，不變的檔案：truth 裡的 events、genotypes、snv_edges、sv、sv_genotypes，以及 cloneprops、treeedges；同一個 VAR_POS 的座標、CN、HP、CLUSTER 也不變。
- 會變的檔案：資料檔、pairs、sv、sv_pairs、read_patterns，以及 truth/read_patterns。
- 新增 2 個測試，`cargo test` 56 個全部通過（-j 16）。

**Binary：** `/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_rs`，md5 `dd29c3e7952e3d0311cedcb7752b56ad`。

## Step 2：noise run

- Job `noise_rs`，最多 10 個 process，約 2 小時，240 棵樹全部完成，沒有失敗。
- 輸出在 `/bip8_disk/boyu114/autoexp_20261214_data/noise/rs{1,2}/s*/`。

## Step 3：分數（120 棵樹，三次抽樣依序為 orig/rs1/rs2）

| 指標 | SC7 | A7g | A7g − SC7 |
|---|---|---|---|
| exact | 5/8/5（平均 6.0） | 24/26/28（26.0） | +19/+18/+23（+20.0） |
| K 對 | 50/52/48（50.0） | 58/57/50（55.0） | +8/+5/+2（+5.0） |
| compat | 46/41/39（42.0） | 58/55/48（53.7） | +12/+14/+9（+11.7） |

**分 K 看：**
- K=3：A7g 大勝。compat 差 +17、+20、+22。
- K=4：兩者差不多。compat 差 +2、−3、−2。
- K=5：exact 兩者都是 0。A7g 的 compat 差 −7、−3、−11。

**逐樹在三次抽樣間翻轉的比例：**

| 指標 | SC7 | A7g |
|---|---|---|
| exact | 12% | 17% |
| K 對 | 62% | 39% |
| compat | 56% | 39% |

- 任兩次抽樣之間，compat 不一致的樹：SC7 41–49 棵，A7g 29–35 棵。
- 成對差（A7g − SC7）的 compat 在三次抽樣間有變的樹：75/120。

**重抽 reads 造成的 SD**（逐樹變異加總估計，比只看 3 個總數可靠）：

| 指標 | SC7 | A7g | 成對差 |
|---|---|---|---|
| exact | ≈ 2.2 | ≈ 2.6 | ≈ 2.8 |
| K 對 | ≈ 5.0 | ≈ 4.0 | ≈ 5.9 |
| compat | ≈ 4.7 | ≈ 4.0 | ≈ 5.5 |

這只算到重抽 reads 的雜訊；換一批樹的抽樣雜訊還要另外加上去。

## 檔案

- 腳本：`/bip8_disk/boyu114/main_work/autoexp/20261214/noise/check_rs.sh`、`run.sh`、`score_noise.py`。這三個在 main_work 裡還沒 commit。compat 的邏輯是從 `score_set.py` 複製過來的，原檔沒動。
- 結果：`/bip8_disk/boyu114/autoexp_20261214_data/noise/summary.txt`、`scores.tsv`（逐樹）。
- 檢查用的輸出在 `/bip8_disk/boyu114/autoexp_20261214_data/noise/check/`，沒有刪。
