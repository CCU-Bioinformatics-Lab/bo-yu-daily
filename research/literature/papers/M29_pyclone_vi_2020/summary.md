# M29 PyClone-VI（Gillis & Roth；BMC Bioinformatics 2020）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。補充資料（Additional file 1–4）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。PyClone-VI 是 PhyClone 的同實驗室前身分群工具，也是 haploclone 建樹前分群的直接對照。

## 一句話

- 真值來源：只有模擬（PyClone 生成模型、DREAM SMC-Het 的 BAMSurgeon 合成腫瘤）；PCAWG／TRACERx 沒有真值。輸入：每個 SNV 的 ref／alt 讀數＋major／minor CN＋normal CN＋purity。可跑單樣本（PCAWG 1717 例全是單樣本 WGS）。程式公開（GPL v3）。〔論文〕[L.31、L.68、L.9]
- 方法：把 PyClone 的 Dirichlet process 換成「群數設很大的有限混合」，CCF 限制在格點上，用 mean-field 變分推論取代 MCMC；只做分群與 CCF，不建樹。〔論文〕[L.56、L.40]

## 方法〔論文〕

- 模型：π ~ Dirichlet(α)，z_i ~ Categorical(π)，每群每樣本 CCF φ_kj 取格點 {0, 1/F, …, 1} 上的離散分布；發射分布 H 沿用 PyClone（binomial 或 beta-binomial）。[L.57]
- 群數：不做 BIC 掃描；把 K 設大（實驗用 10／20／40），讓 VI 自己只用到資料需要的群；α 固定 = 1（> 1 傾向多群，< 1 傾向少群）。[L.56、L.61、L.66–73]
- 作者自承：用過多群讓推論自己挑是 heuristic，DP 和 BIC 都不保證估對群數。[L.38]
- 過度離散：為了把每個格點的似然預先算好快取，**beta-binomial 的精度 β 固定，不像 PyClone 那樣估計**。[L.61]（程式預設 `--precision 200`，見 source.md）
- 格點 100 個 ≈ CCF 精度 0.01；深度很高的小 panel 建議用原版 PyClone。[L.37]
- VI 估平均準，但低估變異數 → 突變分派過度自信、CCF 誤差條偏窄。[L.39]
- 多次隨機重啟（100 次）取 ELBO 最佳。[L.66]

## 結果〔論文〕

- 模擬（4 樣本、purity 1.0、CN 1–4、平均深度 100，50／100／1000 個突變，各 100 次）：V-measure 平均差 0.011（PyClone 稍好）；CCF 平均絕對誤差差 0.00036（PyClone-VI 稍好）；快近 100 倍。[L.22–23]
- 改變 purity、誤差率、樣本數：兩者趨勢相同；樣本越多越準。[L.24]
- DREAM SMC-Het 31 例（≤ 10,000 突變）：分群 PyClone-VI 顯著好於 PyClone、QuantumClone；和 PhyloWGS 差異不顯著（p = 0.46）；快 10–100 倍。[L.26–29]
- PCAWG 1717 例單樣本 WGS：突變越多、找到的群越多。[L.31]
- TRACERx 100 例：樣本越多、找到的群越多；單樣本病人被判為 clonal 的突變比例較高（多樣本時下降），即單樣本會把 subclonal 看成 clonal。[L.34]

## 限制

- 〔論文〕群數選擇靠 heuristic，不保證一致 [L.38]；β 固定、不估 [L.61]；CN 用整數輸入，PCAWG 分析直接忽略 subclonal CNV [L.71]。
- 〔推論〕評估指標是 V-measure 與 CCF 誤差，沒有報「群數剛好對」的比例；而 V-measure 對「兩個 CCF 接近的群被併掉」不敏感（同 M11 的問題）。
- 〔推論〕模擬資料由 PyClone 模型自己生成（作者也承認對 PyClone 有利 [L.23]），沒有測「模型錯設」時的群數。

## 對本研究的意義〔推論〕

- **問題 1（5 clone 分不開）**：PyClone-VI 用「K 設大＋Dirichlet α 收縮」決定群數，和 haploclone 的 bootstrap LRT 是兩種不同的群數機制，可以直接拿來當單樣本 hVAF 分群的對照組。它的 α 是唯一調「多切／少切」的旋鈕 [L.61]，可用來檢查我們的少切是資訊不足（任何方法都分不開）還是 LRT 太保守。
- **問題 3（ρ 要外部給）**：PyClone-VI 本身也不估 ρ，而是固定精度 [L.61]——等於這個問題在主流工具裡也沒解，haploclone 從外部給 ρ 並不比 PyClone-VI 差；要自動估就得另找做法（見 M33 SigTracer 的每群 ρ＋指數先驗）。
- **問題 2（subclonal CN）**：PyClone-VI 處理方式是忽略 subclonal CNV [L.71]，沒有可借的解法。

## autoexp 可能方向

1. **（問題 1）PyClone-VI 當單樣本 hVAF 群數對照。** 做法：把 40 棵模擬樹每個 SNV 用「自己那條 HP 的 read」轉成 PyClone-VI 輸入（major_cn=1、minor_cn=0、normal_cn=1、purity=1，等於單倍體），跑 `pyclone-vi fit -c 20 -d binomial -r 20`，數群數剛好 5 的樹數，和 haploclone 的 6/40 比。需要：`pip install pyclone-vi`、現有 diplosim 輸出。便宜第一步：只跑 5 clone 中 CCF 差 < 0.05 的那幾棵，看 PyClone-VI 是否同樣併群。
2. **（問題 1）α 敏感度。** 做法：同一批資料用 PyClone-VI 的 `--mix-weight-prior`（名稱看來即 Dirichlet α，預設 1.0；〔推論〕未讀原始碼確認）掃 0.1／1／10，看群數「剛好 5」比例是否能在不多切 3-clone 樹的前提下上升；若怎麼調都不行，就是資料量本身不夠（可寫進「單樣本上限」）。便宜第一步：挑 1 棵 5 clone 樹掃 3 個 α。
3. **（問題 3）精度格點掃描當自動 ρ 的下限做法。** 做法：在 HG008／HCC1395 上用 `--precision` 掃 {20, 50, 100, 200, 500}，取最大 ELBO 的那個當 ρ 估計，和目前外部給的 ρ 比較群數。便宜第一步：只跑 HG008 一條染色體臂。

## 相關

- [M01](../M01_phyclone_2025/summary.md) PhyClone：同實驗室，沿用 PyClone 發射分布。
- [M11](../M11_myclone_2025/summary.md) MyClone：拿 PyClone-VI 當對手，同樣只報 V-measure。
- [B04](../B04_lung_longread_phasing_2022/summary.md)：long read 肺癌研究用 PyClone-VI 分群。
- [T24](../T24_tarabichi_practical_guide_2021/summary.md)：單樣本低估 subclone、illusion of clonality，和本篇 TRACERx 單樣本結果 [L.34] 一致。
- [M33](../M33_sigtracer_2021/summary.md) SigTracer：每群各自估 ρ，對照本篇「ρ 固定」。
