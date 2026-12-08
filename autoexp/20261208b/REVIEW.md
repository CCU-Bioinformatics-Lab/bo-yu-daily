# autoexp 20261208b 總結（草稿，A1＋C4 結果待補）

期間：2026-12-08 17:56～2026-12-09 08:00（branch `autoexp/20261208b`，起點 tag `autoexp-start-20261208b`）。
其他 repo：haploclone `/bip8_disk/boyu114/haploclone_precluster`（branch `precluster-boot` → `precluster-cn` → `precluster-od` → `precluster-pairs`，依序疊加）；diplosim `main_work/diplosim`（branch `clone-alpha` → `cooccur`）。都沒有 push、沒有合併。

## 結果

### 重建（haploclone 預設預先分群）
| 改動 | 效果（模擬，新評分＝clone 數對＋真值樹形在相容集合內） |
|---|---|
| 群數改用參數 bootstrap 檢定 | 5 clone 調參 3 → 5／20、保留 2 → 6／40；3 clone 16 → 19、19 → 18 |
| 修 EM：M 步考慮零截斷（獨立驗證抓到） | 樹 206 從 3 群 → 正確 5 群；回歸測試無退步 |
| 看 SNV 所在 HP 的拷貝數 | 有 CNA 時 3 clone：HG008 類 1 → 17／20、HCC1395 類 0 → 15／20 |
| 未分相 SNV 不參與擬合（真實資料抓到） | HG008 的 0.49 假群消失；模擬無變化 |
| 可選 beta-binomial（`--precluster-rho`） | 位點雜訊下 3 clone 13 → 17、9 → 19（給對 ρ）；自動估 ρ 無效 |
| 群層級 read 共現（C4＋`--pair-pool`） | 5 clone 保留集群對關係錯誤 36 → 15 對（16 棵變好、2 棵變差，p≈0.001） |
| Rust 平行化 | 5 clone 每棵樹分群約 8 秒（Python 約 8 分鐘） |

- 真實資料：HG008、HCC1395 都是「二項模式把主幹切兩群，給外部 ρ（germline 雜合位點約 0.009）後合成一群」。HG008 另有疑似 p23 自己的 subclone（hVAF 約 0.53、0.21，大多不在 8 株參考集），HiFi 只部分支持，群數取決於 ρ。HCC1395：主幹 97% ＋約 0.44 的 subclone（文獻主幹約 75%，可能是 SNV 表的選擇偏差）。
- 5 clone 的極限：只看 hVAF 時，CCF 差 < 0.05 或 SNV 很少的 clone 本來就分不開；depth 40 → 60 有幫助，60 → 120 不再提升。

### 模擬器（diplosim）
- 恢復 read 共現（`--read-length`、`--snvs-per-mb`），新增局部 cis 聚集（`--cis-cluster-frac`、`--cis-cluster-span`，預設關）。預設輸出逐位元不變。
- 經獨立驗證後確認不用改的：clone CCF 間距（和 TRACERx 合併主幹後相同）、主幹 CCF＝1（HG008 差異 ≤ 2–3%）、樹形（6、7 clone 和 TRACERx 接近）。subclone SNV 分配略不均（差 0.07，不改）。
- 真實資料的新事實：兩株細胞株中 1 kb 內 SNV 配對 98%／89% 在同一條 HP、VAF 幾乎相同（cis 聚集）；HG008 SNV 表約三分之一位在疑似假陽性的熱點。

## 有用與沒用的做法
- 有用：bootstrap 選群數、零截斷正確的 M 步、看拷貝數、未分相不擬合、外部 ρ、群層級共現＋pool、Rust 多執行緒、每個重要結論派獨立驗證（4 次都抓到錯）。
- 沒用：ICL／AIC／NPMLE 選群數、加多亂數起點、只用 1+1 區擬合、共現直接拆群（被分錯的 SNV 騙）、自動估 ρ（和接近的 clone 不可區分）、隨機遞迴樹拓樸、α＝0.3（比較方式錯）、「實測 purity」解讀（其實是 read 層級 ref）。

## 限制
- 模擬和 haploclone 的單一 SNV 模型都是二項；5 clone 的樹形改善樣本中等（20＋40 棵）。
- 拷貝數輸入有錯（subclonal CNA）時，看拷貝數的分群會大量多切（3 clone 3/20）。
- 真實資料沒有真值；HG008 參考樹只是參考。

## 需要使用者決定的事
1. 預設是否改成：預先分群＋群層級共現（`--pair-pool`）。
2. diplosim 的 cis 聚集與共現是否預設開，用哪個參數（f、span、read 長、SNV 密度；目前模擬的配對比 HG008 密約 1.7 倍）。
3. 真實資料的 ρ 要從哪裡量（germline 雜合位點、重複定序、或聯合模型）。
4. subclonal CNA／拷貝數錯誤的處理方向（CN_PREVALENCE 建模、只用高信心區段）。
5. git：branch `autoexp/20261208b` 誤收了約 1.08 萬個 trace 檔（約 175 MB），`git rm` 被權限擋下；push 前要清掉。
6. 記憶檔 `cooccurrence-removed.md` 的更新被權限擋下，要不要改成「12-08 允許加回」。

## 沒處理的意外
- #3（TRACERx 5 clone 樹偏淺，30 棵小樣本）：優先度低。
- #9（subclonal CNA 讓看拷貝數的分群多切）：試了只用 1+1 擬合，沒解決。

## 大膽但沒做的點子
- 樹約束的混合模型（sum rule 綁參數）、AU／RELL 樹形支持度、CN_PREVALENCE 建模、共現的 SNV 層級分群（不靠 MCMC）。

## 方向分布
<subagent 填>

## 探索指標
- 新機制試探：約 15 個；外圈 3 次（相鄰問題、深入、換表示）。
- 意外 9 條；撤回 2 條（#1、#2）；改變方向的：#1（撤回 α 0.3）、#7（看拷貝數）、#8（真實資料的兩個程式問題）。

## 這次新增的產物與回溯
- `autoexp/20261208b/`（腳本、cluster 檔、評分）；`/bip8_disk/boyu114/autoexp_20261208b_data/`（模擬、真實資料輸入、凍結的 binary）。
- haploclone branch `precluster-boot`、`precluster-cn`、`precluster-od`、`precluster-pairs`；diplosim branch `clone-alpha`、`cooccur`。
- 不要這次的成果：main_work `git checkout autoexp/20261208`；haploclone／diplosim checkout 回原 branch。資料夾不能用 rm 刪（權限擋下），要刪請手動。

## 這次的規則
- 派上用場的：獨立驗證（4 次都推翻或修正了結論）、保留集、事先寫定規則、外圈 subagent（指出 TRACERx 合併主幹的問題前就提議檢查）。
- 沒用到的：雜訊用 ≥ 3 種切分重跑基線。
- 缺少的：「重編 binary 前確認沒有 job 在用」（發生 3 次）；「commit 前檢查大檔」；「用 date 取時間」要更強調（多次估錯）。
