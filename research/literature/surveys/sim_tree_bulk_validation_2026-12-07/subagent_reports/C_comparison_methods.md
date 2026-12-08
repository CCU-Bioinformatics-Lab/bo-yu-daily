# C. 模擬輸出怎麼和真實資料定量比較：樹層與 bulk 資料層（2026-12-07）

用途：12-02 週會主軸第 3 項（新版與原版模擬器的逼真度，R5、R6）。本檔只整理文獻做法與判準，不選路線。
已有調查不重寫，只補缺：`../../sim_validation_methods_2026-11-18/`（A 模擬器、B 統計方法）、`../../sim_standards_2026-11-19/`（G 樹拓樸）、`../../truncal_vs_treeshape_2026-11-30/`。
標記：〔論文〕本機 `research/literature/papers/<ID>/fulltext.md` 行號或 PMC 全文；〔論文，轉引〕只讀到他文引述；〔摘要〕只讀到摘要或搜尋摘要；〔推論〕本檔判斷。
本檔所有真實資料都是 short read（WES／WGS）、多區域 bulk 或單細胞。**在本次讀過的論文內，沒找到用 long read 真實資料做模擬 vs 真實比較的研究。**

---

## 1. 結論

1. **領域的定量比較只有三種判準：** (a) 真實值落在模擬分布的某個區間（Coggan 2025：TRACERx 5–95 百分位；Williams 2018：後驗預測 95% 區間）；(b) 固定門檻的擬合度（Williams 2016：R² ≥ 0.98）；(c) 用模擬訓練分類器，把真實病人投影進去（Sun 2017 SVM、Coggan 2025 ABC-ML）。樹層多半只「看圖說一致」（Raynaud 2018、Noble 2022）。
2. **最接近「比較兩個模擬器誰較逼真」的前例是 Coggan 2025：** 3 個模型對同一個 TRACERx 肺癌世代，逐統計量算「模擬落在真實 90% 區間內的機率」。作者也寫：只看 TMB 分不出好壞模型。這對應 diplosim 的情況：只看總計數，新舊分不出來（11-18 已實測）。
3. **bulk 層的單一摘要統計量已證實不足以分辨演化過程。** 例：1/f 的 R²（McDonald 2018、Tarabichi 2018）；單一樣本的 rAUC（Sun 2017）；深度低於 100× 時 ABC 會偏好中性（Williams 2018）。樹層也一樣：Colless／Sackin 在中性與選擇的模擬下分布相近（Chkhaidze 2019 S 圖）。
4. **跨癌種：** 有多癌種套用（Williams 2016 14 種 TCGA、Sun 2017、Noble 2022、Raynaud 2018 泛癌）。但模擬器多半只有一組通用參數，「適用多癌種」指的是「方法套在多癌種上」，不是「模擬器分別通過各癌種的檢定」。唯一逐統計量量化的 Coggan 只做肺癌。
5. **identifiability 的處理：** 文獻承認、但沒解決。做法只有四種：加多區域或單細胞、用正交訊號（dN/dS）、事先做 power analysis 定最低深度／純度、報「compatible with」而不是「證明」。

---

## 2. 方法總表

| 方法 | 層 | 統計量 | 判準（差多少算一樣） | 代表論文 | 癌種／讀長 | 限制 |
|---|---|---|---|---|---|---|
| 1/f 線性擬合 | bulk | 累積 subclonal 突變數 M(f) 對 1/f 的 R² | R² ≥ 0.98 判中性；VAF 0.12–0.24、純度 ≥ 70%、範圍內 ≥ 12 個突變 | Williams 2016（T45） | TCGA 14 種 WES、胃癌 WGS；short read | 選擇模型也常給 R² > 0.98（T85：原作者程式 66%）；只檢驗一個模型 |
| ABC-SMC＋後驗預測圖 | bulk | 整個累積 VAF 分布（不壓成摘要） | 歐氏距離 < ε 接受；500 個後驗樣本的 95% 區間疊在資料上；Bayes factor 選 subclone 數 | Williams 2018（T51） | AML、乳癌 WGS；肺 WES；TCGA 大腸、胃、TRACERx、MET500；short read，需 > 100× | < 100× 時偏好中性；只能在 diploid 區；圖看重疊，沒有正式 p 值 |
| 4 種距離 vs 理論中性曲線 | bulk | 正規化 M̄(f) 的 Kolmogorov、歐氏、曲線間面積、R² | 以中性模擬的 95% 分位當門檻（偽陽性 5%） | Williams 2018 Methods（T51:171-173） | 同上 | 偵測選擇的 power 只有 61–67% |
| 多區域 ITH 指標＋分類器投影 | bulk（多區域） | fHsub、fHrs、FST、KSD、rAUC | SVM 決策邊界；power＝替代模型落在中性分布 5%／95% 外的比例 | Sun 2017（T46） | COAD、ESCA、LUAD、GBM 等；WES／WGS | 單一樣本只能用 rAUC，分不出 s ≤ 0.01 與 s > 0.05 |
| 逐統計量的「真實區間覆蓋率」 | bulk（多區域） | TMB、clonal illusion、fixed-private 等 | 模擬平均落在 TRACERx 同區數腫瘤的 5–95 百分位；能否重現中位數；表格寫各模型落在區間內的機率 | Coggan 2025（T29，預印本） | NSCLC（LUAD、LUSC），TRACERx WES | 單一癌種；truncal 數無法比（含轉化前突變） |
| ABC，多腺體 CNA 二元矩陣 | bulk（腺體） | 腺體 × CNA 有／無 | ABC 接受；均勻 prior | Sottoriva 2015（T06） | 大腸癌 15 例、349 腺體 | 公共突變排除；只一癌種 |
| ABC-SMC，VAF 與樹枝長 | bulk＋單細胞樹 | 多區 VAF 聯合分布（歐氏）；單細胞樹枝長向量（Wasserstein） | ABC 接受 | Chkhaidze 2019（T47） | 只在合成資料驗證 | 沒對真實資料 |
| 樹形分數 vs clone 數散布圖 | 樹 | Tree score（分支程度）對 clone 數 | 看圖「remarkably concordant」 | Raynaud 2018（T20） | TCGA ~6,000，PhyloWGS 重建；exome | 模擬端是真值樹、真實端是重建樹（Q3 問題）；無數字判準 |
| 模型軌跡與資料點 | 樹（driver 樹） | clonal diversity D、樹深 n、J¹ balance | 資料點落在兩條參考曲線之間（28／35） | Noble 2022 | ccRCC、NSCLC、乳癌、間皮瘤多區域；AML、乳癌、葡萄膜黑色素瘤單細胞 | driver 樹；2D 模型；D 從定序估會偏低 |
| 敏感度分析 | 兩層都有（模型內） | clonal mutation proportion、Shannon／Simpson、driver-branching | 無；沒和真實資料比 | Niida 2020（T40） | 無真實資料 | 只是模型行為地圖 |
| 方法表現的方向一致 | 重建結果 | 各因子對評分的效果 | 模擬與真實效果方向相同 | SMC-Het（Salcedo 2020） | 1 顆真實乳癌 188×；short read | 不比資料、不比樹 |
| PPC／C2ST／MMD | 通用 | 任選 discrepancy | p 值、分類正確率 ≈ 50% | Gelman 1996；Lopez-Paz 2017；pg-gan 2021（B 報告） | 腫瘤模擬上本次沒找到前例 | 先學到觀測雜訊 |

---

## 3. 樹層細節

### 3.1 Raynaud 2018（T20）：clone 數 × 樹形的散布圖
- **比什麼：** Tree score（線性樹 = 0，分支越多越大）對 clone 數。真實端：TCGA 約 6,000 個 exome，ABSOLUTE＋PhyloWGS 重建。模擬端：約 40,000 顆以 μ、s 兩參數的 branching process 腫瘤〔論文〕T20 fulltext:59, 69。
- **判準：** 只有「Observed number of clones and Tree scores of the simulated tumors were remarkably concordant with the inferred values in the human cohort (Fig 3C)」〔論文〕T20:69。沒有距離或檢定。
- **能證明：** 「clone 數多 → 樹幾乎都分支」這個趨勢，模擬也會產生。
- **不能證明：** 模擬分布和真實分布一樣。模擬端用的是真值樹還是重建樹，本檔讀到的段落沒寫清楚〔推論：看描述像真值〕；若是真值，就是 Q3 說的「真值樹 vs 重建樹」混用。
- **讀長：** exome short read。

### 3.2 Noble 2022：driver 樹的 D、n、J¹
- **比什麼：** clonal diversity D（inverse Simpson）、平均 driver 數 n、J¹ balance。資料 7 篇：多區域 bulk（ccRCC、NSCLC、乳癌、間皮瘤）＋單細胞（AML、乳癌、葡萄膜黑色素瘤）〔論文〕轉引自 `../../truncal_rate_timing_2026-11-26/turajlic2018_noble2022_check.md` §2、`../../sim_standards_2026-11-19/subagent_reports/G_tree_topology.md` §4.3。
- **判準：** 「The majority of data points (28 of 35) lie above a trajectory corresponding to sequential selective sweeps … and below a reference curve that represents an intermediate degree of branching」；「Typical J1 values for both this model and the data are between 0 and 0.5」〔論文〕同上。也就是「落在模型產生的範圍內」，沒有百分位或 p 值。
- **能證明：** 某一種空間模式（invasive glandular）產生的樹形範圍涵蓋多數實體腫瘤資料點。
- **不能證明：** 單顆腫瘤的演化過程；樹是 driver 樹，不是全部 SNV 的 clone tree。
- **對 diplosim 的意義〔推論〕：** J¹ 可直接算在 diplosim 樹與 HG008 樹上；但 Noble 的 J¹ 考慮節點大小，diplosim 3 clone 的樹能變化的空間很小。

### 3.3 Chkhaidze 2019（T47）：Colless／Sackin 分不出模式
- 原文 S 圖說：「The balance index-based statistics (sackin, colless with their different normalisation approaches–Yule, PDA) seem to have similar shapes among all four tumour cases, while tip and node Cophenetic distance-based statistics show different trends for neutral versus selective examples」；「Branch length-based statistics give similar results as cophenetic distances」〔論文〕T47:263。
- 它的 ABC 用單細胞樹的「所有枝長向量」，以 Wasserstein 距離比較〔論文〕T47:171。
- **意義〔推論〕：** 樹層要比的應是枝長或 cophenetic 類統計量，不只 Colless。這和既有實測一致：HG008 的 Colless 不矛盾，但末端枝長 CV 在 diplosim 分布第 1.2 百分位（11-18 summary 結論 4）。限制：Chkhaidze 是單細胞 cell tree、只有合成資料。

### 3.4 Sun 2017、Coggan 2025：樹不直接比，比「樹留在 bulk 上的痕跡」
- 兩者都不比樹本身，比多區域突變的分布（區域特有、fixed-private、clonal illusion）。單一 bulk 樣本做不到（見 4.3、4.4）。

### 3.5 本次沒找到的
- 在本機 T 系列全文、Noble／Scott／Chkhaidze、Raynaud 內，**沒找到**「模擬 clone tree 的 Colless／Sackin 分布 vs 真實 clone tree 分布」的正式檢定（KS、百分位、p 值）。最接近的是 Noble（資料點落在曲線之間）和本專案自己的 HG008 百分位做法。
- 樹之間的距離（Kendall–Colijn、RF）用在「模擬 vs 真實」上：本次沒搜尋，未知。

---

## 4. bulk 資料層細節

### 4.1 Williams 2016（T45）：R² ≥ 0.98
- **比什麼：** M(f) 對 1/f 的線性擬合 R²。只用 VAF 0.12–0.24、diploid 區、純度 ≥ 70%、範圍內 ≥ 12 個 private 突變〔論文〕T45:125。
- **判準：** 「this stringent threshold of R2≥0.98 was chosen to prevent over-calling neutrality」〔論文〕T45:61。TCGA 819 例 14 癌種中 259 例（31.6%）通過〔論文〕T45:84。
- **自我檢查：** 用自己的中性模擬重抽 10,000 次，突變率回推平均誤差 1.1%，R² 普遍很高〔論文〕T45:161。也就是「模擬 → 自己的方法 → 回推」，不是模擬 vs 真實。
- **能證明：** 資料與中性模型相容。**不能證明：** 中性（見 4.5 反駁）。

### 4.2 Williams 2018（T51）：ABC＋後驗預測
- **比什麼：** 不用摘要統計量，用「整個累積 VAF 分布」的歐氏距離〔論文〕T51:164。作者明說這是為了避開「inconsistent Bayes factors due to loss of information」〔論文〕T51:162。
- **判準：** ABC-SMC 逐步縮小 ε；Bayes factor 決定 0／1／2 個 subclone；500 個後驗樣本的中位直方圖與 95% 區間疊在真實資料上〔論文〕T51:213-215。這是實質上的後驗預測檢查，但只看圖。
- **先做 power analysis 定資料門檻：** 「Depths of sequencing of less than 100X preclude a robust quantification of subclonal dynamics, and moreover the neutral model is preferred by our Bayesian model selection framework, even when it is false」〔論文〕T51:43；100× 時要純度 ≥ 50% 才能找出 CCF > 30% 的 subclone。
- **頻率學派的替代：** 4 個統計量對中性曲線比，以中性模擬 5% 偽陽性定門檻；power：曲線間面積 67%、R² 61%〔論文〕T51:173。
- **癌種：** AML、乳癌、肺、大腸、胃、轉移（MET500）。全部 short read。

### 4.3 Sun 2017（T46）：多區域 ITH 指標＋SVM
- **比什麼：** 5 個指標：fHsub、fHrs、FST（Hudson）、KSD（區域間 SFS 的 KS 距離）、rAUC（累積 SFS 面積 ÷ 理論中性面積）〔論文〕T46:30-32, 136-140。
- **判準：** (a) power＝替代模型的值落在中性模擬 5%／95% 分位外的比例〔論文〕T46:142；(b) 1,400 顆模擬腫瘤訓練 RBF SVM，真實病人投影到 ICA 空間〔論文〕T46:147。結果：「5 primary tumors were categorized as being compatible with effective-neutrality and 12 with selection, whereas only 3 did not robustly fit either scenario」〔論文〕T46:65。「不屬於任何一類」是唯一的模型不適配訊號。
- **單一樣本的限制：** rAUC 在單一樣本、即使深度高，也難分 s > 0.05 與 s ≤ 0.01〔論文〕T46:38。
- **正交驗證：** dMF/dLF 和 fHsub、FST、rAUC 正相關〔論文〕T46:67。

### 4.4 Coggan 2025（T29，預印本）：3 個模型對同一世代
- **比什麼：** 每個統計量 Si（TMB、clonal illusion、fixed-private 等），按取樣區數 M 分層〔論文〕T29:27。
- **判準（原文）：** 「whether the average of Si(s, M) is ‘TRACERx-plausible’, i.e. whether it falls within the 90% confidence interval for the corresponding summary statistic in comparable real tumours」；也看能否重現 TRACERx 中位數〔論文〕T29:27。圖 7 的表：「the probability that a simulation from model j will produce a summary statistic i within the 90% confidence interval of TRACERx tumours with M samples」〔論文〕T29:83。圖中虛線是 TRACERx 第 5、95 百分位〔論文〕T29:31。
- **結果：** Model 3 在所有統計量上都比 Model 1、2 好；但 clonal illusion 平均仍低於真實中位數，「realistic values are produced only by ‘extreme’ simulations」〔論文〕T29:63, 81。
- **關鍵句：** 「The tumour mutational burden alone is insufficient to distinguish poorly-fitting models (Model 1 and 2) from our best-performing model (Model 3)」〔論文〕T29:109。
- **模型選擇會改變推論：** 用不同模型訓練的 ABC-ML 推 TRACERx 的選擇強度，結果顯著不同（LUAD Model 1 vs 2 p = 2·10⁻³⁰）；作者稱模型假設可能「self-fulfilling」〔論文〕T29:95, 109。
- **限制：** 只有肺癌；truncal 數不能比（真實含轉化前突變）〔論文〕T29:65；模擬的偵測門檻沒完全照 TRACERx 流程〔論文〕T29:87。
- **對新舊模擬器〔推論〕：** 這是最可直接借用的格式：每個統計量一列、每個模擬器一欄、格子填「落在真實區間內的機率」。差別：Coggan 有一整個世代當真實分布；diplosim 目前每組真實資料只有 1 顆腫瘤，只能反過來算「真實值在模擬分布的百分位」。

### 4.5 反駁：單一 VAF 摘要統計量不能分辨過程
- **McDonald 2018（T85）：** 「linearity is a bad test statistic」；用 Williams 的程式換 seed 跑 5,000 次有選擇的模擬，「a majority of simulations (66%) have R2 values greater than 0.98」〔論文〕T85:3, 9。「there is no way of differentiating neutral from selective evolution given the data used in 1 without obtaining additional quantitative molecular information」〔論文〕T85:10。
- **Tarabichi 2018（Nat Genet 50:1630）：** 「R2 > 0.98 is neither necessary nor sufficient for neutral evolution」；並用 dN/dS 在被判為中性的腫瘤中找到選擇訊號〔論文，轉引〕Tung & Durrett 2021 PLoS Comput Biol（PMC7904140）引述。全文本次未取得（PMC、bioRxiv、UCL 皆被擋）。
- **Bozic, Paterson & Waclaw 2019（PMC6788714）：** subclonal driver 的頻率偏向 0 或 1；即使在最容易偵測的參數，driver 落在 CCF 20–80% 的機率「still below 60%」；「the fact that no subclonal driver is present at intermediate frequencies cannot be taken as proof of neutral」〔論文〕PMC6788714 Results Fig 2、Abstract。
- **Noorbakhsh & Chuang 2017（Nat Genet 49:1288）：** 重分析 TCGA，有選擇的模型也能給相近的擬合〔摘要〕。
- **Tung & Durrett 2021（PMC7904140）：** 兩型模型的 SFS 是 c/f^α，α = λ0/λ1；「given enough sequence data the site frequency spectrum can be used to distinguish neutral evolution from one specific type of selection」〔論文〕Discussion。也就是：資料夠多、模型夠窄時可分；一般情況不保證。
- **Balaparya & De 2018（Nat Genet 50:1626）：** 只確認書目，內容未讀。

### 4.6 MOBSTER（T25）：用正交訊號確認分群
- **比什麼：** VAF 擬合 Pareto 尾巴＋Beta 群，reICL 選模型〔論文〕T25:200-205。
- **模擬端：** 150 顆模擬腫瘤，120×、純度 100%〔論文〕T25:41；深度 < 90–100× 或純度低時，尾巴和 subclone「statistically difficult to distinguish」〔論文〕T25:23。
- **真實端：** PCAWG 2,566 WGS；902 例近二倍體、> 30×、純度 > 65%、有尾巴者，尾巴突變 dN/dS ≈ 1、非尾巴 > 1〔論文〕T25:63。
- **判準：** 沒有「模擬 vs 真實」距離；用 dN/dS 當獨立證據。這是 identifiability 的一種處理。

### 4.7 Niida 2020（T40）、Waclaw 2015（T43）、Durrett 2013（T44）
- **Niida：** 只做敏感度分析，50 次 Monte Carlo 平均後畫熱圖；沒和真實資料比〔論文〕T40:48, 60。作者自承 md、P 的範圍「does not cover those for a real tumor」〔論文〕T40:136。
- **Waclaw：** 只做定性比較：轉移病灶形狀「much like those observed in actual metastatic lesions」；用 Ki67 估死亡率範圍〔論文〕T43:9, 67。沒找到統計量比較。
- **Durrett：** 定理對自己的模擬（100 次平均）「almost perfect for m ≥ 2」〔論文〕T44:43；沒和腫瘤資料比。

---

## 5. 通用統計框架（補 B 報告沒寫的部分）

B 報告（`../../sim_validation_methods_2026-11-18/subagent_reports/B_stat_methods.md` §2）已寫 PPC、ABC model choice、SBC、C2ST、MMD／Wasserstein、likelihood、scoring rule 的定義與限制。本節只補「腫瘤文獻實際怎麼用」。

| 框架 | 腫瘤文獻的用法 | 實際判準 | 已知失效 |
|---|---|---|---|
| ABC 擬合 | Williams 2018、Sottoriva 2015、Chkhaidze 2019 | ε 門檻；後驗 95% 區間 | 摘要統計不足時 Bayes factor 不一致（Robert 2011，B §2.2）；Williams 2018 用完整分布避開〔論文〕T51:162；模型都錯時行為非標準（Frazier 2020，B §2.2） |
| ABC model choice | Williams 2018（0／1／2 subclone） | Bayes factor | 低深度時偏好簡單模型〔論文〕T51:43 |
| 模擬訓練分類器＋投影 | Sun 2017（SVM）、Coggan 2025（ABC-ML） | 決策邊界；「不屬於任何類」＝不適配 | 分類器只能在已模擬的模型之間選；Coggan 證實換模型會換答案 |
| 區間覆蓋 | Coggan 2025（真實 5–95%）；本專案 HG008 百分位 | 落在區間內／機率 | 真實只有 1 顆時，只能算真實值在模擬分布的百分位，沒有真實分布 |
| 固定門檻擬合度 | Williams 2016（R² ≥ 0.98） | 門檻 | 門檻任意；不同過程同樣通過（T85） |
| C2ST、MMD | 本次在腫瘤模擬文獻內沒找到前例（關鍵字 classifier two-sample test tumor simulation；讀過的 T 系列全文） | — | 先學到觀測雜訊（B §2.4） |

〔推論〕套到 diplosim：(1) 「新 vs 舊」的 ABC model choice 或 likelihood 比較，答案在設計時就決定（B 已寫）；(2) Coggan 式「逐統計量 × 逐模擬器」表是腫瘤文獻中唯一已用於「比較多個模擬器逼真度」的格式；(3) 統計量要選「新舊有差」的（HP 相關）和「新舊相同但可能和真實不同」的（枝長、VAF 形狀）分開報告，後者只回答「共同部分離真實多遠」。

---

## 6. 跨癌種

| 研究 | 癌種數 | 跨癌種做了什麼 | 模擬器是否分癌種校準 |
|---|---|---|---|
| Williams 2016（T45） | TCGA 14 種 819 例＋胃 WGS | 同一 R² 門檻套全部；通過比例依癌種不同（胃、肺、膀胱高；腎、黑色素瘤、胰低）〔論文〕T45:84 | 否；一個中性模型 |
| Williams 2018（T51） | AML、乳、肺、大腸、胃、轉移 | 同一 ABC 套全部 | 否；突變率等由各樣本推 |
| Sun 2017（T46） | COAD、ESCA、LUAD、NSCLC、GBM、glioma 等 | 同一 SVM 投影 | 否；一組參數，含 Supp 的 deme 大小敏感度 |
| Raynaud 2018（T20） | TCGA 泛癌約 6,000 例 | 一張散布圖比全部 | 否；μ 範圍由 TCGA 突變率定〔論文〕T20:138 |
| Noble 2022 | 6 種（多區域＋單細胞） | 資料點投到模型軌跡 | 不同空間模式對應不同癌種（AML 對非空間模型）；但沒有分癌種檢定 |
| Coggan 2025（T29） | 只有 NSCLC | 逐統計量區間覆蓋 | 是，但只此一種 |
| MOBSTER（T25） | PCAWG 2,566 例 | 同一模型；dN/dS 正交確認 | 否 |
| Gerstung 2020、Dentro 2021（PCAWG） | 38 種組織 | 模擬資料只用來評估重建方法（PhylogicSim500、SimClone1000），不是驗證模擬器逼真度（A 報告 §1.7） | SimClone1000 依 PCAWG 情境做 grid |

- **結論〔推論〕：** 在本次讀過的論文內，沒找到「同一模擬器分別對多個癌種做逼真度檢定，並報告哪些癌種通過」的研究。跨癌種研究的模式是「一個模型、一個判準，看通過比例因癌種而異」。通過比例不同可能來自生物，也可能來自深度與純度（Williams 2016 自己說胃癌 > 90× 可能是通過比例高的原因之一〔論文〕T45:167）。
- 對 R6 的含義〔推論〕：若用 HG008（乳癌細胞株）、HCC1395（乳癌細胞株）、COLO829（黑色素瘤細胞株）三組，癌種有兩種，但三者都是細胞株、單一樣本。能說「方法不只適用一組資料」，不能說「適用多癌種病人腫瘤」。

---

## 7. identifiability：不同過程產生相似 bulk 資料

文獻的直接證據：
1. **VAF 摘要統計量：** 選擇與中性都給 R² > 0.98（T85、Tarabichi）；同一模型同參數、換 seed 結果就不同（T85:9）。
2. **單一樣本：** rAUC 分不出強弱選擇（T46:38）；< 100× 時 ABC 偏好中性（T51:43）；尾巴與 subclone 在低深度不可分（T25:23）；driver 頻率偏向 0／1，中間頻率窗口短（Bozic 2019）。
3. **空間取樣：** 邊界生長下，取樣偏差造成「看起來像 subclone」的群（T47）；一個大 subclone 會讓 truncal 被高估（T48）。
4. **樹重建：** bulk 頻率矩陣常有多棵等價樹，TRACERx 中位每人 3 個解（T81:134）。
5. **模型假設反饋到推論：** 換模擬模型，推出來的選擇強度顯著不同（T29:95, 109）。

文獻的處理方式（都不是解決）：
- **加資料維度：** 多區域（Sun、Coggan、Sottoriva）、單細胞（Chkhaidze、Noble）、long read 同 read 共現（Qi 2019 T81:141 提到可縮小解空間；本專案 11-18 已暫時移除共現）。
- **正交訊號：** dN/dS（MOBSTER、Tarabichi、Sun 的 dMF/dLF）。
- **事先 power analysis：** 在模擬上算出最低深度、純度、突變數，資料不夠就不做推論（Williams 2018、MOBSTER）。
- **用詞降級：** Sun 2017「compatible with effective neutrality does not necessarily imply the complete absence of selection」〔論文〕T46:72；Williams 2018「effectively neutral」。

〔推論〕對本專案：「新版 bulk 統計更接近真實」最多只能寫成「在這些統計量上相容」，和 N3 一致。樹層需要單細胞（HG008 已有）或多區域證據，且要把 cell tree 收成 clone tree 才能比。

---

## 8. 未決問題

1. **真實端只有 1 顆腫瘤：** Coggan 式的「真實 5–95% 區間」需要世代。三組候選（HG008、HCC1395、COLO829）各只有一顆，只能做百分位。要不要把三顆當一個「迷你世代」？三者癌種、取樣、平台都不同，合併的意義不明〔推論〕。
2. **Tarabichi 2018 全文沒讀到：** 只有轉引的結論句。模擬參數與通過比例要回原文。
3. **Noble 2022 的判準細節**（參考曲線怎麼定、J¹ 範圍）只讀到前次調查的引句，沒重讀全文。
4. **樹距離（Kendall–Colijn、RF、cophenetic）用於模擬 vs 真實：** 本次沒搜尋。Chkhaidze 顯示 cophenetic／枝長比 Colless 有區分力，值得補查。
5. **long read：** 在本次來源內沒找到任何 long read 真實資料的模擬比較前例；HP 相關統計量的判準只能自訂，要事先寫下（避免 11-22 的「改門檻」循環）。
6. **新舊模擬器在樹層相同：** diplosim 的樹生成沒改，所以任何樹層比較只回答「CONIPHER／diplosim 共同的樹生成離真實多遠」，不回答新舊差異（11-18 已指出）。

---

## 來源與搜尋範圍

- 本機全文：T45、T51、T46、T29、T85、T25、T40、T43、T44、T06、T20、T47、T48、T81（`research/literature/papers/`）。
- PMC 全文（Europe PMC XML）：PMC6788714（Bozic 2019）、PMC7904140（Tung & Durrett 2021）。
- 只有書目或搜尋摘要：Tarabichi 2018（doi:10.1038/s41588-018-0258-x）、Noorbakhsh & Chuang 2017（doi:10.1038/ng.3876）、Balaparya & De 2018（doi:10.1038/s41588-018-0219-4）。
- 取用前次調查：Noble 2022（`turajlic2018_noble2022_check.md`、G 報告）、Dentro／PCAWG 模擬（A 報告 §1.7）、Robert 2011／Frazier 2020／Lopez-Paz 2017／pg-gan（B 報告）。
- 未納入：ProCESS、SCOUT（使用者已排除）。
