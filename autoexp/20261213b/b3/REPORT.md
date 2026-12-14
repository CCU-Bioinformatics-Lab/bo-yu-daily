（子代理原文，B3：diplosim 不對稱讀錯＋真實錯誤下重評估，2026-12-14；主代理未改寫）

**結論：讀錯本身沒有讓 pairs 失效。SC7 的錯誤率 E 要填「生殖系 SNP 會量到的值」，也就是讀錯加上 HP 錯標，不能只填讀錯；填對以後，在兩種平台的錯誤下都贏基線。** SC4（VAF 那一項固定 E=1e-3）在真實錯誤下全對大幅下降：ONT 從 38 降到 17，PacBio 從 38 降到 7。基線則從 30 降到 19（ONT）、26（PacBio）。
- PacBio 上 SC7 只填讀錯 0.004（實際總錯誤約 0.006）時，35 棵樹把主幹多切出一個約 0.99 的群，全對 17，輸給基線 26。改填 0.006 後全對升到 34，對 SC7 是 17:0（p 1.5e-5），對基線是 13:5（p 0.096），群數對 70 vs 52（21:3，p 0.0003）。
- ONT 上 SC7 填 0.026 時全對 26 vs 基線 19（12:5，p 0.14），群數對 69 vs 49（25:5，p 0.0003）。改填 0.028 沒有更好，全對 22。

| 資料（各 120 棵，K=3/4/5 各 40） | 基線 全對／一對一／群數對 | SC4 | SC7（E＝讀錯） | SC7g（E＝讀錯＋錯標） |
|---|---|---|---|---|
| 無錯（tune2） | 30／40／54 | 38／44／73 | 同 SC4 | – |
| 只有錯標 0.002（n2/oracle，SC7 用 R3 估的 E、eps 0） | 27／38／54 | 23／27／53 | 29／35／67 | – |
| PacBio-like 0.004／0.0016 | 26／34／52 | 7／9／59（多切 49） | 17／21／59（多切 35） | **34／43／70**（多切 2） |
| ONT-like 0.026／0.008 | 19／30／49 | 17／21／50（多切 27） | **26／35／69**（多切 6） | 22／31／63 |

分 K 的全對（基線／最佳 SC7）：PacBio K=3 20/23、K=4 6/11；ONT K=3 15/18、K=4 4/8；K=5 全部 0。SC7 輸的主要是少切（45–51 棵）。

**1. diplosim**：分支 `read-error-20261214`，commit `d058c8d`，worktree `/bip8_disk/boyu114/autoexp_20261213b_data/src/diplosim_err`；沒有 push、合併、co-author。新旗標 `--read-alt-to-ref`、`--read-ref-to-alt`（預設 0）：每條 read 在每個 SNV 獨立讀錯，套在每 HP 計數表（stream 7，在錯標之前）和配對表每條跨越 read（stream 8）；深度和 read 總數不變。和 `--pair-read-error` 同時開會報錯。預設輸出和改前逐位元相同（5 設定 × 3 seed）；`cargo test` 36 全過（新增 2）；DECISIONS.md 加 12-14 一列。限制：計數表和配對表是兩次獨立抽樣，只在分布上一致。

**2. 驗證**（6 棵、3000 個 truncal SNV，加 `--noise-profile ont --artifact-frac 0`）：ONT 自己 HP 上 ref 2.69%、另一 HP alt 0.97%（HG008 生殖系 2.57%／0.78%，truncal 2.91%／0.52%）；PacBio 0.55%／0.34%（HG008 0.38%／0.16%，truncal 0.53%）。另一 HP alt 偏高約 0.2 個百分點（G1 的 0.78% 已含錯標，這裡又加了 0.002；`--read-ref-to-alt` 應約 0.006，推論）。副作用：ONT 有 432 個原本 0 alt 的 SNV 因 ref→alt 被叫出（約 0.4%）。

**做法**：基線同 `sets/run_set.sh` 的 `run`；SC4 用 `n1/sc4_na.py`，SC7 用 `r3/sc7_na.py`（凍結未改）。eps 等於讀錯率（ONT 0.026、PacBio 0.004）。評分 `bin/score.py`。**SC7g 是看到 PacBio 多切之後才加的一組**，規則只定一次（讀錯＋錯標 0.002），沒有再調。

**檔案**：`b3/`（validate.py、run.sh、run_g.sh、score_b3.py、summary.txt）；資料 `/bip8_disk/boyu114/autoexp_20261213b_data/b3/{ont,pb,ont_g,pb_g}/s<seed>/`；新 binary `b3/bin/diplosim_new`。
**重跑**：`... job run b3_eval -- bash autoexp/20261213b/b3/run.sh`（約 75 分鐘）；`... job run b3_g -- bash autoexp/20261213b/b3/run_g.sh`（約 30 分鐘）；`python3 autoexp/20261213b/b3/score_b3.py`；`python3 autoexp/20261213b/b3/validate.py /bip8_disk/boyu114/autoexp_20261213b_data/b3/val/ont/s*`
**建議**：SC7 的 E 規則改成「生殖系雜合 SNP 在 ALT 那條 HP 上的 REF 比例」（本來就含錯標）；再用 `--read-ref-to-alt 0.006` 重做 ONT 對齊 G1。
