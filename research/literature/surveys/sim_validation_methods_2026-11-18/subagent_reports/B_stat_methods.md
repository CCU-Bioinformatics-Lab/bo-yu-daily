# B. 比較「模擬器 vs 一份真實資料」的統計方法調查

日期：2026-11-18。用途：11-18 週會待辦 1（模擬器怎麼驗證，先開放探索，P3、P4）。本檔只列方法與適用性，不選路線。
標記：〔論文〕(URL)＝原文或摘要頁核對過；〔程式〕＝本 repo 程式；〔推論〕＝我的推論，未經文獻或實測。
說明：論文多半只看了摘要頁或索引頁，沒逐頁讀全文；細節數字以原文為準。

---

## 0. 先講結論

1. **在 SNV-only、1+1 區域下，新模擬器（diplosim）是舊模擬器（CONIPHER）的「加 HP 欄位」版本；總 ref／alt 的分布完全相同。** 所以任何只用總計數（REF_COUNT、VAR_COUNT、DEPTH、VAF 直方圖）的比較，兩者理論上分不出來；Bayes factor 期望值是 1，分類器正確率期望是 50%。〔程式〕〔推論〕
2. **能區分兩者的只有 HP 解析的統計量**：alt 是否只在一條 HP、每條 HP 的深度比例、HP 內的 alt 比例（≈ 2×VAF）、同 read 共現（N11/N10/N01/N00）。但舊模擬器根本不輸出這些欄位，所以要比較，必須先替舊模型「補一個 HP 觀測模型」（例如 read 隨機分 HP、alt 不綁 HP）。這個補法由我們定，結論會受補法影響。〔推論〕
3. **「alt 只在一條 HP」在真實資料上幾乎一定成立**（體細胞 SNV 發生在一條染色體上，這是生物事實），所以「新 vs 舊」在這一項一定是新的贏；這個勝利不需要統計檢定，也沒什麼資訊量。較有資訊量的問題是：**diplosim 的 HP 觀測細節（深度平衡、共現次數、read 長度）和真實差多少**，這是「單一模擬器 vs 真實」的適配度問題（PPC、two-sample test 類方法）。〔推論〕
4. **只有一份真實樣本**時：SNV 層級的統計量（每個 SNV 一筆）有上萬筆觀測，可以做檢定；樣本層級的特徵（樹形、群數、purity）只有 n=1，不能估變異，也不能檢定。〔推論〕
5. **所有「最終特徵相似」的方法都不能證明樹或演化過程正確**（N3、P3）：不同樹可以產生同分布的計數。樹的正確性要靠獨立證據（單細胞，待辦 3）。〔推論〕

---

## 1. 前提：兩個模型在程式裡到底差在哪

- 總深度：`depth ~ Poisson(coverage × cn / mean cn)`，alt ~ Binomial(depth, VAF)。這段是 CONIPHER 的 `get_total_reads` 移植，新舊相同。〔程式〕`diplosim/src/sequencing.rs:144-151`
- HP 拆分是**事後**加在總計數上：alt 全部給 SNV 所在的 HP X（另一條 HP 的 alt 固定為 0），ref 以 Binomial(ref, p_other) 分到另一條 HP，`p_other = f_O / (f_X − m + f_O)`。〔程式〕`diplosim/src/hp.rs:68-104`（`hp2_alt: 0` 在 `:97`）
- 推論：1+1、無 CNA 時，令 m＝該 SNV 的突變細胞比例（含 purity），p_other = 1/(2−m)。合併後另一條 HP 的深度 ~ Binomial(D, (1−m/2)/(2−m)) = Binomial(D, 1/2)。所以 **HP 深度比例是精確的 Binomial(D, 0.5)，沒有過度離散**。〔推論，由上兩段程式代數推得〕
- 共現：只產生**同 HP**、距離 < `read_length` 的 SNV 對；跨越 read 數 ~ Poisson(coverage/2 × (L−d)/L)，L 是固定讀長；每條 read 的 11/10/01/00 由克隆比例決定。〔程式〕`diplosim/src/pairs.rs:53-90`
- **巢狀關係：** 舊模型 = 新模型把 HP 資訊邊際化（加總 HP1+HP2）。這是精確等式，不是近似。〔程式〕〔推論〕

### 1.1 哪些統計量能分辨兩個模型（SNV-only）

| 統計量 | 新舊能否區分 | 說明 |
|---|---|---|
| 總 depth 分布、VAF 直方圖、VAF 峰位置 | **不能** | 兩者同分布〔推論〕 |
| 每個 SNV「alt 只出現在一條 HP」的比例 | 能（若舊模型補「alt 隨機分 HP」） | 新模型＝100%；真實資料受 phasing 錯誤影響會略低於 100%〔推論〕 |
| HP 內 alt 比例 alt_X/(ref_X+alt_X) | 能 | 新模型 ≈ m（＝2×VAF）；補隨機 HP 的舊模型 ≈ VAF〔推論〕 |
| SNV 落在 HP1 的比例 | 能（若舊模型不定義 HP 就無此量） | 新模型 Binomial(n, 0.5)；HP1/HP2 跨染色體可能對調（O1），只能在 phase block 內解讀〔推論〕 |
| HP 深度平衡 depth_HP1/(depth_HP1+depth_HP2) | 新舊都可補成 Binomial(D,0.5)，**不一定能區分** | 但能測 diplosim 和真實的差距（真實可能過度離散）〔推論〕 |
| 同 read 共現 N11/N10/N01/N00 | 能 | 舊模型完全沒有；新模型的模式受樹（巢狀 vs 分支）決定〔程式〕`pairs.rs` |
| 跨越兩個 SNV 的 read 數 vs 距離 | 能測 diplosim vs 真實 | diplosim 用固定讀長，真實 ONT 讀長分布寬〔程式〕〔推論〕 |

---

## 2. 方法逐一評估

每項格式：核心想法 → 套到這裡 → 能證明 → 不能證明 → 需要的資料 → 真實樣本數 → 只有一份樣本時的失效方式。

### 2.1 Posterior predictive check（PPC）

- **核心：** 用模型在資料上的 posterior 產生 replicated data，比較「實際資料的 discrepancy」和「replicated 的分布」，得到 posterior predictive p-value。計算幾乎免費，只要已有 posterior 抽樣。〔論文〕Gelman, Meng & Stern 1996, Statistica Sinica 6:733–807 (https://www.cs.columbia.edu/~blei/fogm/2023F/readings/GelmanMengStern1996.pdf)
- **套到這裡：** 對真實 HG008 計數先擬合參數（purity、群數、CCF——例如用 haploclone 或 PyClone 類模型），再用 diplosim 依這些參數模擬很多次，比較 test statistics：HP 深度平衡的變異數、「alt 單一 HP」比例、共現數 vs 距離曲線、VAF 直方圖形狀。
- **能證明：** 模型「在某個特定面向」和真實資料不一致（p 很小）。適合找出 diplosim 少了什麼（例如過度離散、讀長分布）。〔推論〕
- **不能證明：** 模型正確；也不能證明樹正確（不同樹給出同樣的計數）。PPC p-value 在 prior 下平均不一定 uniform，偏保守，學界有爭論。〔論文〕Gelman 部落格討論 (https://statmodeling.stat.columbia.edu/2014/08/11/discussion-sander-greenland-posterior-predictive-checks/)
- **資料：** 真實的 HP 拆分計數 + 共現計數；diplosim 的參數擬合流程。
- **樣本數：** 本來就是為單一資料集設計的，**1 份即可**。〔論文〕同上
- **一份樣本的失效方式：** (a) 用同一份資料擬合又檢查，"double use of data" 會讓檢定偏保守；(b) 只能檢查 SNV 層級的統計量，樹形、群數只有 1 個觀測；(c) 若 diplosim 參數是為了這一份樣本挑的，等於 overfit。〔推論〕
- **評語：** 最直接、最適合「單一模擬器 vs 一份真實」；不直接回答「新 vs 舊哪個較近」。

### 2.2 ABC 與 ABC model choice（兩模擬器的 Bayes factor）

- **核心：** 不算 likelihood，從 prior 抽參數 → 模擬 → 若 summary statistics 接近真實就接受。model choice：把模型標籤也當參數，接受比例估 posterior model probability。
- **重要陷阱：** summary statistics 對單一模型是 sufficient，不代表對「模型選擇」sufficient；資訊流失可導致不一致，即使資料與計算無限也選不到真模型。〔論文〕Robert, Cornuet, Marin & Pillai 2011, PNAS 108:15112 (https://pmc.ncbi.nlm.nih.gov/articles/PMC3174657)。後續給出 summary 要滿足的條件：兩模型下 summary 的期望值要不同。〔論文〕Marin, Pillai, Robert & Rousseau, "Relevant statistics for Bayesian model choice" (https://ar5iv.arxiv.org/html/1110.4700)
- **改良：** 把模型選擇改成 random forest 分類，再用第二個 random forest 估 posterior 機率；對 summary 選擇較穩健。〔論文〕Pudlo et al. 2016, Bioinformatics 32:859 (https://arxiv.org/abs/1406.6288)
- **模型都錯時：** ABC 在 misspecification 下行為非標準，可信區間覆蓋率失效。〔論文〕Frazier, Robert & Rousseau 2020, JRSS-B 82:421 (https://arxiv.org/abs/1708.01974)
- **套到這裡：** 這正好是 Robert 2011 的「條件」案例：**若 summary 只用總計數，兩模型期望值完全相同 → Bayes factor ≡ 1，ABC model choice 沒有資訊。** 用 HP 解析的 summary 才有用，但舊模型要先補 HP 觀測模型。〔推論〕
- **能證明：** 在選定的 summary 下，哪個模型相對較能產生像真實的資料。
- **不能證明：** 絕對適配度（兩個都錯時，仍會選一個）；樹正確。
- **資料：** 真實 summary；兩模型各自的 prior 與大量模擬。
- **樣本數：** 形式上 1 份可做。
- **一份樣本的失效方式：** prior 要自己定（purity、群數、樹形），結果對 prior 敏感；兩個都 misspecified 時 posterior 會集中在「較不錯」的那個，但那可能只反映共同的雜訊模型（例如 Poisson depth）。〔推論〕
- **評語：** 對「新 vs 舊」問題，ABC model choice 的答案在設計階段就幾乎決定了（看 summary 用不用 HP）。成本高、資訊少。

### 2.3 Simulation-based calibration（SBC）

- **核心：** 從 prior 抽參數 → 模擬資料 → 跑推論 → 看真參數在 posterior 樣本中的 rank；校準正確時 rank 直方圖是平的。〔論文〕Talts et al. 2018, arXiv:1804.06788 (https://arxiv.org/abs/1804.06788)
- **套到這裡：** **SBC 完全不用真實資料。** 它驗證的是「推論演算法（haploclone）在 diplosim 資料上的 posterior 是否校準」，屬於待辦 2（模擬內部檢查），不是待辦 1。〔推論〕
- **能證明：** haploclone 的 posterior（例如 CCF、群數）在模型正確時沒有系統偏差。
- **不能證明：** diplosim 接近真實。
- **一份樣本的失效：** 不適用（沒用真實資料）。
- **評語：** 應列在「模擬內部檢查」路線，不能回答老師的問題；寫報告時要分開（P3）。

### 2.4 Classifier two-sample test（C2ST）／discriminator realism test

- **核心：** 訓練分類器分辨兩組樣本；held-out 正確率接近 50% 表示分不出來。統計量單位直觀，null 分布簡單，分類器的不確定性可指出差異在哪。〔論文〕Lopez-Paz & Oquab, ICLR 2017 (https://arxiv.org/abs/1610.06545)
- **群體遺傳學的前例：** pg-gan 用「真實 vs 模擬」分類器當 discriminator，正確率接近 1 表示模擬沒抓到真實特徵。〔論文〕Wang et al. 2021, Mol Ecol Resour 21:2689 (https://pmc.ncbi.nlm.nih.gov/articles/PMC8596911)
- **套到這裡：** 以 SNV（或 SNV 對）為單位：特徵 = (depth, ref_HP1, alt_HP1, ref_HP2, alt_HP2, 距離, 共現)。真實 SNV vs diplosim SNV，各上萬筆，用 cross-validation 正確率。也可分別算「真實 vs 新」「真實 vs 舊（補 HP）」兩個正確率比較。
- **能證明：** 在給定特徵下兩組可分／不可分；feature importance 可指出差在哪一欄。
- **不能證明：** 分不出來 ≠ 相同（可能分類器太弱或特徵不夠）；不能證明樹正確。
- **資料：** 真實 SNV 層級的 HP 拆分計數；模擬時 purity、depth、群結構要先對齊，否則分類器只學到「depth 不一樣」。
- **樣本數：** SNV 層級 1 份樣本即可。
- **一份樣本的失效方式：** (a) **分類器最先抓到的是觀測雜訊**：真實 ONT 有 unphased reads、mistag、phase block 邊界、CNA 區、mapping bias；diplosim 刻意不模擬這些（N1）。結果正確率會接近 100%，但原因是觀測限制，不是生物。必須先把真實資料限制到「已 phase、1+1、高 mappability」區域，或接受這是觀測模型差異。(b) SNV 不是 iid（共用同一棵樹、同一 purity），CV 分折要以染色體或 phase block 分，避免洩漏。〔推論〕
- **評語：** 對「哪一欄差最多」很有診斷力；但報告時要分開「生物差異」和「觀測限制差異」。

### 2.5 MMD／energy distance／Wasserstein

- **MMD：** RKHS 單位球內函數期望值的最大差；有 quadratic-time 與 linear-time 版本，可做 permutation 檢定。〔論文〕Gretton et al. 2012, JMLR 13:723 (https://www.jmlr.org/papers/v13/gretton12a.html)
- **Energy distance：** 基於樣本間距離的 U/V 統計量，可用於 goodness-of-fit 與兩樣本檢定。〔論文〕Székely & Rizzo 2013, JSPI 143:1249 (https://pages.stat.wisc.edu/~wahba/stat860public/pdf4/Energy/JSPI5102.pdf)
- **Wasserstein：** 把資料當 empirical distribution，直接比，不經 summary；也可當 ABC 的距離。〔論文〕Bernton et al. 2019, JRSS-B 81:235 (https://arxiv.org/abs/1905.03747)
- **套到這裡：** 同 C2ST 的 SNV 特徵向量，算 MMD(真實, 新)、MMD(真實, 舊+HP)。低維時（例如只看 HP 內 alt 比例一維）Wasserstein-1 很直觀：兩個直方圖要搬多少質量。
- **能證明／不能證明：** 同 C2ST；距離有大小，可排序兩個模擬器。但「差多少算一樣」仍要另外定義（例如以模擬自身兩次重抽的距離作 null）。〔推論〕
- **一份樣本的失效方式：** 同 C2ST；kernel／bandwidth 選擇影響結果；計數資料受深度主導，要先標準化（例如用比例，不用原始計數）。〔推論〕
- **評語：** 比 C2ST 透明、無需訓練；適合作為 PPC 的 discrepancy。

### 2.6 直接 likelihood 比較（held-out log-likelihood、AIC/BIC）

- **可行性：** 兩模型的觀測模型都是 Poisson depth × binomial（或 binomial mixture over clusters），likelihood 可直接寫出來，不需要 ABC。〔程式〕`sequencing.rs:144-151`、`hp.rs:68-104`〔推論〕
  - 新模型每個 SNV：P(D) × P(alt | D, m/2) × P(ref_O | ref, 1/(2−m)) × P(HP label)。等價於 P(D) × Binomial(depth_X | D, 1/2) × Binomial(alt_X | depth_X, m)，HP label 為潛變數（50/50）。〔推論〕
  - 舊模型：P(D) × Binomial(alt | D, m/2)。
- **關鍵問題：兩者的資料空間不同。** 舊模型的 likelihood 是總計數的；新模型是 HP 計數的。直接比 log-likelihood 沒有意義。正確做法二選一：〔推論〕
  - (a) 在總計數上比：新模型的邊際 likelihood **恰好等於** 舊模型 → 差值 0。這本身是一個可報告的結論：「在總計數上兩者等價」。
  - (b) 在 HP 計數上比：替舊模型補 HP 觀測模型（例如每條 read 獨立 50% 分 HP，alt 不綁 HP），再比 held-out log predictive density。
- **AIC/BIC：** 若 HP 機率固定 0.5，新模型沒有多出自由參數（只有潛變數），AIC/BIC 罰則相同，比較退化成 likelihood 比較。若把 HP 機率當參數，屬巢狀模型；likelihood ratio test 在 mixture／邊界參數時漸近分布不是標準 χ²。〔推論；邊界問題的經典文獻 Self & Liang 1987 本次未核對原文〕
- **Held-out：** PSIS-LOO 可從 posterior 抽樣估 pointwise 預測正確度，並給兩模型差值的標準誤。〔論文〕Vehtari, Gelman & Gabry 2017, Stat Comput 27:1413 (https://arxiv.org/abs/1507.04544)。這裡可以以 SNV 或 phase block 為單位留出。
- **能證明：** 在 KL 意義下哪個模型離真實較近（對選定的資料空間）。
- **不能證明：** 模型對；若兩者共用同一個錯的部分（Poisson depth、無過度離散、固定讀長），差值只反映不共用的部分。樹正確性同樣不能證明。〔推論〕
- **一份樣本的失效方式：** 參數要從同一份樣本估；SNV 非 iid → 標準誤低估（建議以 phase block 或染色體分組 LOO）。〔推論〕
- **評語：** 這是**最便宜、最精確**的「新 vs 舊」比較，因為 likelihood 是 closed form。但結論大概可預期：(a) 差 0、(b) 新模型大勝（alt 單一 HP）。真正的資訊在「新模型離真實還差多少」——用 PPC 檢查 residual。

### 2.7 Proper scoring rules

- **核心：** strictly proper score 讓「報出真分布」得分最佳；log score、CRPS、energy score 等。〔論文〕Gneiting & Raftery 2007, JASA 102:359 (https://apps.dtic.mil/sti/pdfs/ADA459827.pdf)
- **套到這裡：** log score = 2.6 的 held-out log-likelihood。若模擬器只能抽樣、不想寫 likelihood（例如共現部分），可用 energy score／CRPS：只需模擬樣本即可算。對計數資料，CRPS 對尾部比 log score 穩健。〔推論〕
- **能證明／不能證明：** 同 2.6；兩模型都錯時，不同 score 可能排序不同，要事先固定用哪一個。〔推論〕
- **一份樣本：** 可用，SNV 層級逐點計分取平均。

### 2.8 「同輸入」設計（same-input design）

- **核心：** 給兩個模擬器同一棵樹、同一 CCF、同一 purity、同一 depth，只讓「要比較的機制」不同，再各自和真實比。這是控制變因的實驗設計，不是一個統計量。〔推論〕
- **套到這裡：** 輸入取自真實樣本的估計（例如 HG008 八株參考樹與各克隆比例），新舊各模擬 R 次，用 2.1–2.7 任一個 discrepancy 和真實比。
- **能證明：** 在相同生物輸入下，差異來自 HP 機制本身。
- **不能證明：** 輸入（參考樹）正確；若參考樹錯，兩者會一起錯（P1：要回查參考樹）。
- **一份樣本的失效：** 輸入是從同一份資料估的，有循環論證風險；需要 R 次模擬給出「模擬自身變異」當 null。〔推論〕
- **規則衝突提醒：** CLAUDE.md O6 寫「HG008 不模擬」。用 HG008 參考樹餵 diplosim 屬於「模擬 HG008」，和 O6 字面衝突。是否允許「為了模擬器驗證而用 HG008 參數模擬」需要使用者或週會決定。〔會議〕CLAUDE.md O6；11-18 待辦 1 指定「和真實資料比」

---

## 3. 對照表

| 方法 | 回答的問題 | 用真實資料 | 1 份樣本可行 | 能分辨新舊 | 主要風險 |
|---|---|---|---|---|---|
| PPC | 單一模型哪裡不像真實 | 是 | 是 | 間接（各做一次） | double use；只測 SNV 層級 |
| ABC model choice | 兩模型相對機率 | 是 | 形式上可 | 只在 summary 含 HP 時 | summary 不足（Robert 2011）；prior 敏感；misspecification |
| SBC | 推論是否校準 | **否** | 不適用 | 否 | 屬於模擬內部檢查 |
| C2ST | 兩組可否分辨、差在哪欄 | 是 | 是（SNV 層級） | 是 | 先學到觀測雜訊；SNV 非 iid |
| MMD／energy／Wasserstein | 分布距離 | 是 | 是 | 是 | 「多近算一樣」要另定；尺度選擇 |
| Likelihood／LOO／AIC | KL 距離較近者 | 是 | 是 | 只在 HP 資料空間 | 資料空間不同；共同錯誤被抵消 |
| Proper scoring | 預測分布優劣 | 是 | 是 | 同上 | score 選擇影響排序 |
| 同輸入設計 | 控制變因 | 是 | 是 | 是 | 輸入估自同資料；O6 衝突 |

---

## 4. 一份真實樣本的共通限制〔推論〕

1. **兩個層級的 n 不同：** SNV 層級 n ≈ SNV 數（上萬），可檢定；樣本層級（樹形、群數、purity、克隆比例）n = 1，任何方法都無法估這些量的模擬 vs 真實分布差。
2. **SNV 不獨立：** 同一棵樹、同一 purity、同一 phase block 造成相依；p-value 與標準誤會過度樂觀。對策：以染色體或 phase block 為單位 block bootstrap／分組 CV。
3. **Overfit：** 若用這一份樣本調 diplosim 參數，再用同一份樣本評估，結果沒有外推性（記憶：diplosim gaps < 0.1 不必細調）。對策：參數只取「先驗設定」或從另一半染色體估、另一半評估。
4. **觀測模型差異：** diplosim 刻意不模擬 HP0、mistag、read 錯誤（N1）。真實資料必須先過濾到可比較的子集，否則所有方法的差異都被觀測雜訊主導。這個過濾本身要寫清楚規則。
5. **相似 ≠ 樹對（N3、P3）：** 以上所有方法都比較「最終特徵」。即使全通過，也不能說 diplosim 的演化過程正確；那要靠單細胞（待辦 3）或已知樹的獨立資料。

---

## 5. 沒找到的部分

- 在 WebSearch（關鍵字：simulator validation bulk tumor haplotype-resolved counts、ABC model choice nested model marginalised）本次沒找到「比較兩個 bulk 腫瘤 SNV 模擬器 vs 一份真實資料」的專門方法論文。結論中「新舊在總計數上等價」「alt 單一 HP 一定勝」屬於 〔推論〕，依據是本 repo 程式。
- Box 1980（prior predictive check）、Self & Liang 1987（LRT 邊界）本次未開原文核對，只作背景，不當證據。
