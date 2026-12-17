# 群數怎麼選：固定 α vs 動態門檻（貝氏決策）vs 上限（2026-12-17）

**使用者：** 「動態調整門檻，依照不同資料」「我要的就是幾群」「先用 3 個 clone 的，模擬 50 棵樹」；之後「用第 1 種過濾 alt ≥ 2 重算群數對和上限」。

**設定：** 第 8 頁同 50 棵（直線 25＋分支 25，3 clone 含主幹、1000 SNV、purity 1、40×、1+1、無雜訊、無拷貝數；輸入 `/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s*/in`）。觀測＝每個 SNV 自己 HP 上的 alt／深度，二項混合，rate＝CCF。

- 現行：haploclone 預先分群（`exp/precluster-ktest`，α 0.05、40 份 bootstrap）。
- 固定 α：同一支腳本的 bootstrap 檢定（95% 分位）。
- 貝氏決策：K 群與 K+1 群各模擬 60 份，觀測 LR 在哪一邊的密度較高就選哪邊（`bayes_k.py`）。
- 上限：真值參數（EM 從真值精修）vs 最好的 K−1 群，同一貝氏規則。

重跑：`bash run.sh`、`python3 score.py > summary.txt`；過濾版 `bash filt.sh`、`python3 score_alt2.py > summary_alt2.txt`（中間檔 `/bip8_disk/boyu114/feature_eval_20261212_data/bayesk_20261217/`）。

## 結果〔實測〕

不過濾（`summary.txt`，真值 K＝3）：

| 做法 | 群數對 | 少切 | 多切 |
|---|---|---|---|
| haploclone 現行 | 41 | 9 | 0 |
| 固定 α 0.05（本腳本） | 39 | 11 | 0 |
| 貝氏決策 | 21 | 7 | 22 |
| 上限（只比 2 vs 3） | 43 | 7 | 0 |

- 貝氏決策失敗（vs 現行 4:24，p 0.0002）：K+1 模型從同一份資料擬合，假的一群也會產生像實際資料的 LR，每步約一半機率多切 → 機制錯。
- 現行離上限只差 2 棵。

過濾 alt ≥ 2（`summary_alt2.txt`；真值＝過濾後仍有 ≥ 5 個可分相 SNV 的 clone，5 棵變成 2 群）：

| 做法 | 群數對 | 少切 | 多切 |
|---|---|---|---|
| haploclone 現行 | 39 | 11 | 0 |
| 上限 | 42 | 8 | 0 |

- 修好：看不到的 clone（第 41、42、8 棵等）被移除，5 棵 2 群全對。
- 新壞：第 7、19、30、38、39 棵（CCF 0.02–0.10 的低頻 clone）被併。推測原因：過濾只留下 alt 較多的 SNV，低頻 clone 的觀測 VAF 被高估，haploclone 的二項模型沒有考慮「alt < 2 看不到」（未驗證）。
- 上限要打折：第 7、19、38 棵上限判對但 2×ΔLL 為 0.0，等於擲銅板。

## 下一步（待使用者決定）
haploclone 預先分群的似然改成截斷二項（只看得到 alt ≥ 2），預期救回低頻 clone。

## 截斷修正（只分群，不建樹；`minalt.sh`、`score_cluster.py` → `summary_cluster.txt`）〔實測〕
haploclone branch `precluster-minalt-20261217`（worktree `/bip8_disk/boyu114/feature_eval_20261212_data/src_minalt`）新增 `--precluster-min-alt <m>`：只用自己 HP 上 alt ≥ m 的 SNV 擬合，似然在 m 截斷（預設 1＝原本的零截斷；5 棵逐位元相同、cargo test 全過）。輸入同 alt ≥ 2 過濾。
| 分群 | 群數對 | 少切 | 多切 | 一對一 | SNV 分對（平均） |
|---|---|---|---|---|---|
| 現行（零截斷） | 39 | 11 | 0 | 33 | 95.9% |
| 截斷在 2 | 42 | 8 | 0 | 33 | 96.0% |
- 群數對 3:0（第 7、38、39 棵，p 0.25）；回到不過濾時的水準（41）和上限（42）。
- 一對一不變（2:2）：救回群數的 3 棵，第三群找到了，但 SNV 分配仍錯（多數決對應不成一對一）。

## 配對不一致規則（只分群；`pair_rule.py`、`score_rule.py`）〔實測，無雜訊〕
同一個 clone 的兩個 SNV 在同一條 read 上只會出現 11 或 00；群內出現 10／01 的 read，表示這群混了兩個 clone，除非是 SNV 被分錯群。
規則（凍結，COST = 10）：群內有不一致 read 的 SNV 對，若兩個 SNV 都「移到別群的代價」（自己 HP 二項對數似然差）> 10，這群算混群，群數 +1。
- 探索（同 50 棵，`pair_discord.txt`、`discord_explain.txt` → `summary_rule_explore.txt`）：純群的不一致全來自分錯的 SNV，代價 0.1–5.0；真混群 86.9–167.4。群數對 42 → 46，4:0（p 0.125），修好第 19、25、34、60 棵，0 多切。
- 新樹驗證（`fresh.sh`，seed 1001 起前 25 棵直線＋25 棵分支，`fresh_seeds.txt`；規則先凍結 → `summary_rule_fresh.txt`）：

| 新的 50 棵 | 群數對 | 少切 | 多切 |
|---|---|---|---|
| HP 分群（截斷在 2） | 36 | 13 | 1 |
| ＋配對規則 | 43 | 6 | 1 |

  7:0（p 0.016），多切那棵加規則前就多切。
- 限制：只在無讀錯下成立；真實 ONT ALT→REF 約 2.6% 會讓同 clone 也出現不一致 read，要加讀錯模型。第 4、24、28、30 棵群內沒有不一致 read，規則幫不上（親子 CCF 相近時，只有「有親代、沒子代」的細胞帶訊號）。
