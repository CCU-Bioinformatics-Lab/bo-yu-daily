# 第 9 頁補充：HP 預先分群後，樹形只靠讀數配對（2026-12-15）

**使用者 2026-12-15：** 「我要的是預先分群，然後只看 read-pair 能重建成甚麼樣子」；選「HP 分群＋只靠配對排樹」。

**設定：**
- 和特徵檢查 2（`../2026-12-12d_feature_eval_pairs/`）相同：同 50 棵（直線 25＋分支 25）、同輸入、同凍結執行檔與參數、haploclone seed 1。
- 只多加 `--pair-weight 100`，讓樹形幾乎只由配對決定。haploclone 沒有關掉 VAF 的選項，VAF 項仍在，但權重相對小 100 倍。
- 預先分群和原本的 hpp 組逐位相同（例如 s5：3 群，大小 500／482／18）。
- 重跑：`bash run.sh 100`；`python3 score.py > summary.txt`。

## 結果（`summary.txt`，seed 1）〔實測〕
| 整棵樹全對 | 不給 HP | 給 HP | 給 HP＋配對（權重 1） | 給 HP＋只靠配對（權重 100） |
|---|---|---|---|---|
| 直線樹 25 棵 | 1 | 16 | 18 | 17 |
| 分支樹 25 棵 | 3 | 3 | 10 | 9 |
| 合計 50 棵 | 4 | 19 | 28 | **26** |

- **只靠配對 vs 給 HP：** 26 vs 19（8:1，p 0.039）。
- **只靠配對 vs 配對權重 1：** 26 vs 28（0:2，p 0.5），差異不顯著。
- **解讀：** 分群固定後，樹形的改善幾乎全部來自配對；VAF 在排樹時幾乎沒有額外貢獻。分支樹 3 → 9，正是 VAF 分不出「兄弟 vs 上下」、配對分得出的那一類。
- 群數對從 40 降到 38：預先分群相同，但 MCMC 排樹時仍可能把群併掉或拆開。

## 檔案
- 沒用到的：`vaf_only.py`。它是中途寫的「總 VAF 預先分群」輔助腳本，使用者改選 HP 分群後就沒用。

## 補充：同一分群下，純 HP 建樹 vs 純 read pair 建樹（`summary_fixed.txt`）〔實測〕
**使用者 2026-12-15：** 「純 hp 重建和 read pair 重建的差異，同統一分群下」。

**設定：**
- 三組都用 `-c` 固定同一份 HP 預先分群（`hp/s*/run_hp.precluster.tsv`），只換排樹用的證據；haploclone seed 1。
- A1 模式不接受分群檔，所以「純 HP」改用 `hp_counts.py`：每個 SNV 的 ref/alt 換成它那條 HP 上的計數，拷貝數設 1+0，預期 VAF = CCF（HP 的解析度）。HP 為 NA 的 SNV 保留總計數與 1+1。
- 重跑：`bash run_fixed.sh`；`python3 score_fixed.py > summary_fixed.txt`。

| 整棵樹全對（同一分群） | 總 VAF 建樹 | 純 HP 建樹 | 純 read pair 建樹（權重 100） |
|---|---|---|---|
| 直線樹 25 棵 | 16 | 16 | 17 |
| 分支樹 25 棵 | 3 | 2 | 9 |
| 合計 50 棵 | 19 | 18 | **26** |

- **純 HP vs 總 VAF：** 18 vs 19（1:2），沒有差別。HP 讓 CCF 更準，但分群已經固定，加總規則本來就排不出兄弟還是上下。
- **純 read pair vs 純 HP：** 26 vs 18（9:1，p 0.021）。多對的幾乎都是分支樹（2 → 9）。
- **結論：** HP 的用處在分群（第 6 頁 4 → 19）；分群固定後，排樹靠 read pair，HP 幫不上。
- 一對一的上限是 33 棵；read pair 組有 3 棵因為兩群被放到同一個節點，群數變少（41 → 38）。

## pair 也參與分群（2026-12-15，`run_pairclust.sh`、`score_pairclust.py` → `summary_pairclust.txt`）
haploclone main 4f85f67，seed 1，50 棵；排樹一律 pair 權重 100。
- 對照（main、只用 HP 分群）26，和第 9 頁 read pair 組完全相同（0:0）。
- `--precluster-pairs` 23、`--precluster-pairs-split` 23（兩者結果逐棵相同）。對照 3:6，p 0.51：救回 26、35、45，弄壞 3、11、16、38、22、63（多為 SNV 分錯群）。
- 分群錯的 18 棵：只有 s41 因拆群把群數修對（但樹形又排錯，兄弟被排成父子），沒有一棵變成全對；12 棵「兩群合併」都沒有被拆開。
- 結論：在 5 SNV/Mb、20 kb 這組設定下，pair 參與分群沒有幫助，同 autoexp 20261212 P2 與 12-12g 的結論。

### 為什麼弄壞（`why_pairclust.py` → `why_pairclust.txt`）
- 每棵樹只有 8～13% 的 SNV 有任何 pair（中位數 0 對）。
- 真正被分群改壞的只有 s3、s16、s38（親子、CCF 接近）：各搬動 98／34／98 個 SNV，其中只有 6／1／12 個有 pair；搬動主要來自 EM 用 own-HP VAF 重新估群中心，不是 pair 提供的資訊。
- 其餘 3 棵弄壞（s11、s22、s63）與 3 棵救回（s26、s35、s45）都只搬動 ≤4 個 SNV，屬於排樹的隨機起伏。
- 合併的群看不出來：s24（CCF 0.94／0.92 親子）兩群之間只有 1 對 pair，且沒有不一致的讀數；親子 CCF 接近時，不一致讀數只來自兩者 CCF 差的那一小部分細胞。

### 改法：錨定的 pair 修正（`run_anchored.sh`，haploclone `exp/precluster-pairs-anchored`，`--precluster-pairs-anchored`）
- 各群 rate 由 HP 分群的分配算一次後固定，沒有 pair 的 SNV 不搬動。
- 結果 26 棵全對，與不用 pair 分群相同（對照 1:1，救回 s35、弄壞 s22）；比原本的 pair 修正 23 棵多 3 棵（5:2，p 0.45）。
- s3、s16、s38 只搬動 5／1／7 個 SNV（原本 98／34／98），三棵都回到全對。
- 分群錯的 18 棵仍然沒有一棵救回：改法只止住傷害，pair 太稀，不足以改善分群。

## 密集設定：pair 參與分群（`run_dense.sh`、`score_dense.py` → `summary_dense.txt`）
同 50 棵樹（真值樹相同），讀長 100 kb、每 Mb 25 個 SNV；haploclone_anchored（727e8a5），seed 1，排樹 pair 權重 100。
- 至少有 1 對 pair 的 SNV：90.0%（稀疏設定 9.3%）。
- 全對：只用 HP 分群 30；pair 修正 35（5:0，p 0.062）；修正＋拆群 36（8:2，p 0.11）；錨定修正 34（4:0，p 0.12）。
- 兩群合併：HP 11 → 拆群 3（群數對 39 → 44），但拆開的 8 棵只有 4 棵（25、34、60 等）變全對，其餘仍有 SNV 分錯。
- 原本的 pair 修正在密集時不再弄壞樹（0 棵），錨定版反而少救 s19。
- 結論：pair 夠密時，pair 參與分群有幫助（方向一致，但 50 棵下單一比較未達 p < 0.05）；稀疏時沒幫助。

## 25 kb、每 Mb 5 個（`run_25kb.sh`、`score_dense.py r25k` → `summary_r25k.txt`）
pair（一條 read 穿過兩個 somatic 位點，四種讀數 = HP1-1-1／HP1-1-0／HP1-0-1／HP1-0-0）。
- 至少有 1 對 pair 的 SNV：11.7%（20 kb 9.3%、100 kb＋每 Mb 25 個 90%）。
- 全對：只用 HP 分群 27；pair 修正 25；修正＋拆群 25；錨定修正 29（2:0，p 0.5）。
- 和 20 kb 一樣：原本的 pair 修正弄壞 s3、s16、s38；錨定版不弄壞，但幾乎沒救回。合併的群 14 → 12。

## 一條 read 跨 ≥3 個 somatic 位點：先數有多少（`multisite_count.py` → `multisite_count.txt`）
同 HP、讀長 L 內能同時放下 ≥3 個 SNV 的 SNV 比例（上限；真實 read 還要剛好蓋到）：
- 20 kb、每 Mb 5 個：0.40%（有同 HP 鄰居 9.8%）；25 kb、每 Mb 5 個：0.60%（12.3%）；100 kb、每 Mb 25 個：62.9%（91.1%）。
- 真實密度下每棵樹約 4–6 個 SNV，而且它們本來就在 pair 裡 → 不可能改變分群或樹形，沒有實作模擬器的逐條 read 輸出。

## PyClone-VI vs haploclone HP 分群（`run_pyclone.sh`、`score_pyclone.py` → `summary_pyclone.txt`）
同 50 棵（20 kb、每 Mb 5 個），只看分群。PyClone-VI（autoexp 20261211 的 venv，`-c 10 -r 10 --seed 1`）。
| | 群數對 | 一對一 | 兩群合併 | 多切 | SNV 分對 |
|---|---|---|---|---|---|
| haploclone HP 預先分群 | 41 | 33 | 9 | 0 | 94.4% |
| PyClone-VI 總讀數 beta-binomial | 27 | 19 | 23 | 0 | 85.8% |
| PyClone-VI 總讀數 binomial | 38 | 25 | 10 | 2 | 86.3% |
| PyClone-VI 同 HP 讀數 beta-binomial | 38 | 34 | 12 | 0 | 95.0% |
| PyClone-VI 同 HP 讀數 binomial | 39 | 29 | 4 | 7 | 93.4% |
- 一對一 vs haploclone HP：總讀數 1:15（p 0.0005）、1:10（p 0.04）；同 HP beta-binomial 1:0（只多 s41）；同 HP binomial 1:5。
- HP 合併的 9 棵：同 HP binomial 有 4 棵切成 3 群，但只有 s41 切對，其餘第三群切錯。→ 換成 PyClone-VI 的模型沒有改善空間；差別來自 HP 資訊，不是分群程式。

## HP 分群合併的 9 棵（`hp_merged9.py` → `hp_merged9.txt`）
d = 兩群 CCF 差 ÷ 每個 SNV 同 HP VAF 的標準差（同 HP 深度約 20）。
1. **觀測不到（模擬出的 clone 幾乎沒有讀數）3 棵**：s41（CCF 0.0004，94 個 SNV 中 93 個 alt＝0、只有 1 個能分相）、s42（CCF 0.010，194 個中 157 個 alt＝0；另一群 0.062）、s8（一個 clone 只有 1 個 SNV）。真實資料裡這些 SNV 不會被 call 到。
2. **CCF 太接近（d < 1）3 棵**：s24（0.944／0.920，d 0.42；主幹也被部分併入）、s4（0.470／0.379，d 0.83）、s28（0.573／0.493，d 0.72，且小群只有 16 個 SNV）。
3. **小 clone、差距中等（SNV 17–37 個，d 1.0–1.4）3 棵**：s25（0.458／0.309，37 個）、s34（0.313／0.190，19 個）、s60（0.356／0.248，17 個）。群平均的標準誤約 0.02，差 0.11–0.15 約 5 倍標準誤，原理上看得到 → 群數檢定（bootstrap）可能太保守，是 haploclone 可改進的地方。
