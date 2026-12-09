# autoexp 20261208b 總結

期間：2026-12-08 17:56～2026-12-09 04:30（截止 08:00，提早收尾理由見文末）。main_work branch `autoexp/20261208b`，起點 tag `autoexp-start-20261208b`。
其他 repo（都沒有 push、沒有合併）：
- haploclone `/bip8_disk/boyu114/haploclone_precluster`：`precluster-boot` → `precluster-cn` → `precluster-od` → `precluster-pairs`（建議的版本）→ `precluster-fraccn`（研究選項）。
- diplosim `main_work/diplosim`：`clone-alpha` → `cooccur`（預設輸出逐位元不變）。

## 結果

### 重建（haploclone 預設預先分群）——主要進展
| 改動 | 效果（模擬；新評分＝clone 數對＋真值樹形在相容集合內） |
|---|---|
| 群數改用參數 bootstrap 檢定 | 5 clone 調參 3 → 5／20、保留 2 → 6／40；3 clone 16 → 19、19 → 18 |
| 修 EM：M 步考慮零截斷（verify_1 抓到） | 例：樹 206 從 3 群變成正確的 5 群；回歸測試無退步 |
| 看 SNV 所在 HP 的拷貝數 | 有 CNA 時 3 clone：HG008 類 1 → 17／20、HCC1395 類 0 → 15／20 |
| 未分相 SNV 不參與擬合（真實資料抓到） | HG008 的 0.49 假群消失；模擬無變化 |
| 可選 beta-binomial（`--precluster-rho`，外部 ρ） | 有位點雜訊時 3 clone 13 → 17、9 → 19 |
| 群層級 read 共現（C4＋`--pair-pool`） | 5 clone 保留集群對關係錯誤 36 → 15 對（16 棵變好、2 棵變差，p≈0.001） |
| Rust 多執行緒 | 每棵 5 clone 樹分群約 8 秒（Python 版約 8 分鐘） |

- 共現的比較（5 clone 保留 40 棵）：SNV 層級 A1 找回真值 clone 130／200 → 加共現 145／200（15 棵變好、0 棵變差）；但預先分群本身就有 154／200，再加群層級共現後群對關係 225／240 最好，且快 100 倍以上。**建議流程：預先分群（bootstrap、看拷貝數）＋群層級 C4 `--pair-pool`。**
- 5 clone 的極限：只看 hVAF 時，CCF 差 < 0.05 或 SNV 很少的 clone 分不開；depth 40 → 60 有幫助、60 → 120 不再提升。
- 弱點：拷貝數輸入有錯（subclonal CNA）時大量多切（3 clone 3／20）。一半原因是 `tools/diplosim_to_haploclone.py:40` 把小數拷貝數截斷（四捨五入後 9／20）；用小數拷貝數只擬合 c≈1 的 SNV 時 3 clone 17／20 但 5 clone 1／20；所有 SNV 對 m 取邊際的 Python 原型 15／20、4／20，但在 clonal CNA 護欄上 HCC1395 類 15 → 11／20（多切 9），不採用。沒有同時解決的版本。
- 真實資料（和模擬分開報告）：HG008、HCC1395 都是「二項模式把主幹切兩群，給外部 ρ（germline 雜合位點 0.009–0.011）後合成一群」。HG008 另有疑似 p23 自己的 subclone（hVAF 約 0.53、0.21），HiFi 只部分支持。HG008 BAM 的 read 共現：加共現後 MAP 樹三個 seed 都是 0.88 → {0.53, 0.21} 分支（去重複後仍是），但 verify_5 指出直接證據偏弱、集中在 chr15 一個異常位點 → 兩群關係「證據不足」。

### 模擬器（diplosim）
- 恢復 read 共現（`--read-length`、`--snvs-per-mb`），新增局部 cis 聚集（`--cis-cluster-frac`、`--cis-cluster-span`）。都預設關。
- 確認不用改：clone CCF 間距（TRACERx 合併主幹後和 α＝1 相同）、主幹 CCF＝1（HG008 差 ≤ 2–3%）、6／7 clone 的樹形。
- 已知差異（交使用者）：TRACERx 5 clone 樹比 diplosim 淺（不是抽樣誤差，p < 0.001）；subclone SNV 分配略不均（差 0.07）；模擬的共現配對比 HG008 密約 1.7 倍；cis 聚集只對上「1 kb 內同 HP 比例」。
- 真實資料新事實：兩株細胞株 1 kb 內 SNV 配對 98%／89% 同一 HP；HG008 SNV 表約三分之一在疑似假陽性熱點；ONT 的 alt→ref 錯誤約 0.2%。

## 有用與沒用的做法
- 有用：bootstrap 選群、零截斷 M 步、看拷貝數、未分相不擬合、外部 ρ、群層級共現＋pool、Rust 多執行緒、每個重要結論派獨立驗證（5 次，每次都推翻或修正了東西）、保留集與事先寫定的規則。
- 沒用：ICL／AIC／NPMLE、加多亂數起點、只用 1+1 擬合、共現直接拆群、自動估 ρ、隨機遞迴拓樸、α＝0.3（比較方式錯）、「實測 purity」解讀、排除小數拷貝數 SNV。

## 限制
- 模擬是二項、拷貝數已知；5 clone 的改善在 60 棵模擬樹上、單一 MCMC seed。
- 真實資料沒有真值；HG008 參考樹與 HiFi 只是旁證。
- 共現在真實資料上：同一條 read 被多對重複計分（模擬沒有這個問題），要先去重複。

## 需要使用者決定的事
1. haploclone 預設是否改成「預先分群＋群層級共現（`--pair-pool`）」，以及何時合併 `precluster-pairs` 回 main。
2. diplosim 的共現與 cis 聚集是否預設開、參數（read 長、SNV 密度、f、span）。
3. 真實資料的 ρ 來源（germline 雜合位點、重複定序或聯合模型）。
4. subclonal 拷貝數：轉檔的 `int()` 截斷要不要改成四捨五入（影響之前所有含 CNA 的模擬），工具要不要支援小數拷貝數。
5. TRACERx 5 clone 樹偏淺是否要處理。
6. git：branch `autoexp/20261208b` 誤收約 1.08 萬個 trace 檔（約 175 MB），`git rm` 被權限擋下，push 前要清。
7. 記憶檔 `cooccurrence-removed.md` 的更新被權限擋下，要不要改成「12-08 允許加回」。

## 沒處理的意外
- #9（subclonal CNA）：部分處理，沒有同時解決多切與少切的版本。
- #3（TRACERx 5 clone 偏淺）：確認不是抽樣誤差，原因（觀測或生物）未查。

## 大膽但沒做的點子
- 在 Rust EM 裡對 m 取邊際（嘗試 47 的 Rust 版）；樹約束的混合模型（sum rule 綁參數）；AU／RELL 樹形支持度；共現的 SNV 層級分群（不靠 MCMC）；HG008 共現逐 read 用 HiFi／單細胞核對。

## 方向分布（不帶 context 的 subagent 依機制分群，47 個嘗試）
1. 預先分群的選群數與擬合（1+1）：9 個（1、3、7、8、9、10、14、15、19）。
2. 分群時考慮拷貝數：7 個（26、33、34、42、43、46、47）。
3. read 共現：9 個（17、35–39、41、44、45）。
4. diplosim 和 TRACERx 比：7 個（2、4、11、12、13、16、25）。
5. HG008 高 VAF 層、purity、主幹 CCF：7 個（5、6、18、20–23）。
6. 位點過度分散 ρ：3 個（29–31）。
7. haploclone 用在真實 bulk：3 個（27、28、32）。
8. 局部 cis 聚集：2 個（24、40）。
- 外圈 4 次：相鄰問題、深入、換表示、深入。涵蓋工具、模擬器、真實資料三端，不算狹窄，但 25 個集中在 1–3 組。採用的改動都來自 1–3 組。

## 探索指標
- 新機制試探約 20 個；升級：bootstrap、拷貝數、群層級共現。
- 被試探結果擋掉的候選 vs 被預估擋掉的：約 12 vs 1（樹約束混合）。
- 意外 9 條；撤回 2 條；改變方向的：#1、#7、#8、#9。
- 獨立驗證 5 次，撤回或修正 6 個結論。

## 這次新增的產物與回溯
- main_work：`autoexp/20261208b/`（腳本、cluster 檔、評分、LOG、驗證報告 verify_1–5）、`tools/diplosim_to_haploclone.py`（套回共現轉檔）、`lab_report/INDEX.md` 一列。
- `/bip8_disk/boyu114/autoexp_20261208b_data/`：模擬、真實資料輸入（HG008／HCC1395）、HG008 共現配對、凍結的 binary（`bin/`）。
- haploclone branch `precluster-boot`、`precluster-cn`、`precluster-od`、`precluster-pairs`、`precluster-fraccn`；diplosim branch `clone-alpha`、`cooccur`。
- 不要這次的成果：main_work `git checkout autoexp/20261208`；haploclone／diplosim checkout 回原 branch。資料夾不能用 rm 刪（權限擋下），要刪請手動。

## 這次的規則
- 派上用場：獨立驗證（5 次都抓到錯）、事先寫定規則＋保留集、外圈 subagent、假設卡的放棄條件。
- 沒用到：雜訊用 ≥ 3 種切分重跑基線。
- 缺少的：(1) 重編 binary 前確認沒有 job 在用（發生 3 次，後來改成凍結 binary）；(2) commit 前檢查大檔；(3) 寫 LOG 時間前一律先 `date`（多次估錯）；(4) 真實資料的配對類統計要先去重複。

## 提早收尾的理由
- 04:30 時剩下約 3.5 小時（> 20%）。清單上的項目已各做過試探：小數拷貝數（嘗試 46、47）、共現（35–45）、ρ（29–31）。剩下的（Rust 版 m 邊際 EM、樹約束混合、AU／RELL）各需要數小時開發，且是否值得做取決於使用者對上面「需要使用者決定的事」的選擇（例如是否採用共現預設、是否改轉檔）。第四次外圈（02:21）的候選都已處理。

## 使用者決定（2026-12-09，收尾後）
- 1：haploclone 預先分群＋`--pair-pool` 已合併並 push，`--pair-pool` 預設開（a4fb55f）。
- 2：diplosim 共現與 cis 聚集已合併並 push，預設關，不改（c3a7680）。
- 3：ρ 來源 → **下一輪 autoexp 先自己試**；沒效再照論文建議（germline 雜合位點 HP1／HP2 比估 ρ，M19／M41，見 `research/literature/surveys/phyclone_connected_2026-12-09/summary.md`）。
- 4：拷貝數**維持整數**。轉檔 `int()`（＝floor）若真的影響結果，就比較 floor 與 ceil 兩種取整，選一種；不改成小數。
- 5：TRACERx 5 clone 樹偏淺 → **交給下一輪 autoexp 處理**（本機 Zenodo 有作者用同框架產生的 500 棵模擬樹，見 M40）。
- 6：175 MB trace 由使用者自己用指令從 branch 歷史移除。
- 7：記憶已更新。
