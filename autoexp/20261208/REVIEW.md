# autoexp 20261208 總結

期間：2026-12-08 16:37～18:00（branch `autoexp/20261208`，起點 tag `autoexp-start-20261208`）。試跑，約 80 分鐘。

## 結果
**主線：用 HP 的 SNV 預先分群工具（`hp_precluster.py --zero-trunc --restarts 5`）＋ haploclone base `-c`**
- 3 個 clone、depth 60、purity 1，以樹為單位（兩個 haploclone seed 都對）：

  | | clone 數對 | 完整重建（clone 數＋樹形） | 樹形與資料相容 |
  |---|---|---|---|
  | A1 全程取樣（11-20 基準，調參 20 棵） | 13 | 9 | — |
  | 預先分群 v7（調參 20 棵） | 16 | 9 | 16 |
  | 預先分群 v7（保留 20 棵，沒看過） | 19 | 12 | 19 |
- 完整重建和 A1 打平（配對 2 比 2，差異在雜訊內）；clone 數多 3 棵。不能說「勝過」A1。
- SNV 層次（旁證）：ARI 中位數 0.974 vs A1 0.963，40 次中 14 次較高、3 次較低；CCF 誤差中位數 0.007 vs 0.005。
- 速度：同取樣設定下約快 100 倍（haploclone 每棵樹 2 個 seed 約 16 秒 vs A1 約 25 分鐘；獨立驗證更正，我原本誤寫 1000 倍）。分群本身用 numpy 版每棵樹約 3 秒（嘗試 15，輸出和純 Python 版逐位元相同）。
- haploclone 取樣在不可辨認的樹上直線／分支各 50%，和真值無關；只有直線可行時 96% 直線。偏好直線是 MAP 取最高 log_p 造成（直線高約 0.65），不是 prior（兩者 log_prior 相同）。
- 樹形：所有樹形錯誤都落在「單一 sample 下直線和分支都符合 sum rule」的情況；能分辨時 20/20 對。新寫的 `feasible_trees.py` 列出所有相容樹形，clone 數對的 35 棵中，真值樹形 35/35 在集合內，平均 1.7 種。
- depth 40（11-22 後的固定設定）、3 clone、20 棵新樹：群數對 15/20，失敗的多是 CCF 差 ≤ 0.06；相容集合 15/15 含真值。A1 沒跑。
- **5 個 clone 時變差很多**：clone 數對只有 3/20；就算把 CCF 差 < 0.1 的真值 clone 當一群，也只有 9/20。原因是 BIC 判定證據不足（不是程式卡住）。A1 的 5-clone 對照：<見下方，跑完才填>。

**第二線：模擬器逼真度**
- 只試了一個機制：purity 0.97。HCC1395 的總 VAF 從「不像」變「像」（KS 0.156 → 0.063），HG008 沒變（肩過量）。purity 0.97 沒有實測依據，只算探索。

## 有用與沒用的做法
- 有用：HP 自己那條的 VAF 當分群量（期望＝CCF，解析度是總 VAF 的兩倍）；擬合時排除 HP alt＝0 的 SNV（真實資料不會有）；EM 多起點（修好 3 棵多切，沒有副作用）；用真值 CCF 判斷樹形可辨認性。
- 沒用：加長取樣 10 倍（樹形一致率沒變）；ICL（把 8 棵對的合併掉）；AIC（多出的群多半是假群，保留集多切 3 棵）。

## 限制
- 只有 SNV、1+1、purity 1、depth 60；模擬和 haploclone 都是 binomial，模型一致。
- 3 clone 的樹形只有兩種，「全猜直線」就能拿到不少分數（調參 10、保留 15 棵，比 haploclone 選的還好）。
- 保留集沒跑 A1（時間不夠），保留集上沒有 A1 對照。
- 5 clone 只有 20 棵。

## 需要使用者決定的事
1. 評分要不要改成「clone 數對＋真值樹形在相容集合內」？單一 sample 下原本的「樹形對」量到的是 prior 偏好，不是重建能力。
2. 預先分群工具要不要正式搬進 haploclone（目前是 Python 原型，在 `autoexp/20261208/`）？HP 模式（a1）不接受 cluster file（`haploclone/src/main.rs:444`），要改程式才能讓 HP 資訊同時用在分群和建樹。
3. 5 clone 的少切：要不要接受「BIC 保守、少切」的取捨，還是要找其他準則？

## 沒處理的意外
- 3（已部分處理：EM 多起點修好樹 1、118）。
- 5（HG008 單一 purity 解釋不了 VAF 0.85–1.0 的形狀）：時間不夠。
- 6（5 clone 少切）：已查明是 BIC 的判定，不是 bug；改善方法未找到。

## 大膽但沒做的點子
- 把預先分群做進 haploclone（Rust），讓 A1 的 HP likelihood 也能用 cluster file。
- 親緣學的 AU 檢定／RELL bootstrap，給每個相容樹形一個支持度，而不只是列出來。
- 參數 bootstrap 似然比檢定選群數（McLachlan 1987），取代 BIC／AIC。
- 用沒看過的細胞株（COLO829）驗證 purity 0.97 的效果。

## 方向分布（不帶 context 的 subagent 依機制分群）
- 預先分群的混合模型本身（似然、EM 起點、選群數準則）：7 個（嘗試 1、2、5、6、7、11、12）。
- haploclone 取樣長度：1 個（3）。
- 推廣性驗證（保留集、5 clone）：2 個（4、10）。
- 相容樹形列舉（含外圈試探 A 的可辨認性判斷）：1 個（9）。
- 模擬器逼真度（purity 0.97）：1 個（8）。
- 外圈 1 次，動作「換方向」。之後 6、7、11、12 又回到調分群模型。**探索偏窄**：12 個嘗試中 7 個在同一個模型內部。

## 探索指標
- 新機制試探數：5（另有 3 個推廣性驗證：保留集、5 clone、depth 40）（可辨認性判斷、purity 0.97、相容樹形列舉、AIC、haploclone 取樣比例）；升級 1（相容樹形列舉）。
- 被試探結果擋掉的候選 vs 被預估擋掉的：3（加長取樣、ICL、AIC）vs 0。
- 意外 7 條；改變方向的 2 條（2、4 → 改評分方式與輸出形式）。

## 這次新增的產物與回溯
- `autoexp/20261208/`：`hp_precluster.py`、`feasible_trees.py`、`vaf_purity_trial.py`、批次腳本、各 run 的 cluster 檔與評分（trace 目錄在 `.gitignore`，留在磁碟）。
- `/bip8_disk/boyu114/autoexp_20261208_holdout/`：保留集 20 棵（work）、5 clone 20 棵（work5）、depth 40 的 20 棵（work40）、purity 試驗（vaf_p*）。
- `tools/eval_diplosim_haploclone.py` 被設成唯讀（開場 PROTOCOL 規定）；要恢復：`chmod u+w tools/eval_diplosim_haploclone.py`。
- 不要這次的成果：`git checkout diplosim-v1`。資料夾不能用 rm 刪（權限擋下），要刪請手動。

## 這次的規則
- 派上用場的：假設卡的放棄條件（ICL、加長取樣都靠它快速停）；獨立驗證 subagent（抓到 1000 倍的錯）；外圈方向 subagent（直接指出樹形不可辨認，改變評分方式）；保留集。
- 沒用到的：雜訊用 ≥3 種切分重跑基線（時間不夠，以 seed 一致率推估）；EDA 的單筆敏感度。
- 缺少的：時間很短（80 分鐘）時的節奏規則；`date` 要在每次寫 LOG 前取（我前面估錯時間約 25 分鐘）。
