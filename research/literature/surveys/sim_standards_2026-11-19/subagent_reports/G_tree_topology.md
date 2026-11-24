# G：diplosim 的 clone tree 樹形與 clone 數有沒有真實腫瘤依據

日期：2026-11-19。範圍：樹拓樸（topology）與 clone 數。不重做 `C_bio_evidence.md`（Scott 2020、Noble 2022 摘要、HG008 Colless 實測）與 `09_HOW_SIMULATORS_ARE_BUILT.md` §6（Yule／PDA／TSSB 對照）的內容，只在其上補充。

驗證參考規則：單細胞（任何技術）與 long read 可當參考；short-read multi-region bulk（TRACERx、PCAWG）只寫「背景，不可當驗證參考」。

## 0. 結論（先講）

1. **CONIPHER 原作者給的理由是組合學理由，不是生物學理由。** TRACERx 421 論文 Methods 寫：先產生 full binary tree 再隨機刪葉，"because every tree with n nodes can be equivalently expanded and refined into a full binary tree"（引 El-Kebir 2015）。這句話只說明「任何樹都能細化成 binary tree」，沒有說明「這個抽法的機率分布像真實腫瘤」。〔論文〕Frankell 2023, Methods "Simulating tumour phylogenetic tree topology"（https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10115649/fullTextXML）
2. **而且這個理由在程式上不成立。** 刪葉只會減少子節點，所以產生的樹每個節點最多 2 個子節點。真實資料裡有一個 clone 下面接 3 個以上 subclone 的樹（見 §4），diplosim 永遠產生不出來。〔程式〕`diplosim/src/topology.rs:57-65`、`:97-107`；〔推論〕
3. **clone 數的依據只來自 TRACERx（short-read multi-region bulk）。** 「8–30 個 clone、每個 sample 3–8 個」是 TRACERx 421 觀察值，屬背景，不可當驗證參考。單細胞資料顯示 clone 數取決於解析度（定序細胞數、panel 大小），不是固定的生物量（§4.2）。
4. **在我們固定的 3 clone 設定下，diplosim 只有兩種樹：66% 一條直線（truncal→A→B），34% truncal 下面兩個兄弟。** 這是本檔用 Python 照 `topology.rs` 重寫後模擬 20,000 次的結果。〔推論，依程式模擬〕
5. **理論上，Yule 形狀有一個明確的適用條件：中性、細胞可交換（exchangeable）的生長，而且看的是 cell tree，不是 clone tree。** 單細胞 cell tree 的實測（DLP+ sitka、CRISPR lineage tracing）都偏離 Yule，偏不平衡（§4.3、§5）。clone tree 在偵測門檻下的樹形分布，在本次搜尋範圍內沒找到解析結果。
6. **總結：** 沒有找到任何論文拿「Yule 二分＋刪葉」產生的 clone tree 分布去和真實腫瘤 clone tree 分布比過。這個規則的依據是「方便、可覆蓋所有 binary 樹」，不是生物證據。〔推論，基於 §3 各工具引用的理由〕

## 1. diplosim 實際產生什麼樹

規則（〔程式〕`diplosim/src/topology.rs`）：

1. 葉 1..n 遞迴二分，每次左邊葉數在 1..n−1 均勻抽，再洗牌（`:57-65` `split`，`:81-95`）。
2. 加一個 normal root 接到 truncal clone（`:68-79` `make_tree`）。
3. 隨機刪葉，直到剩 n+1 個節點（n 個 tumour clone＋normal）（`:97-107` `prune_tree`）。
4. `n` 就是 `--n-clones`（`src/lib.rs:71`）。

本檔照上面規則用 Python 重寫（scratchpad `val2/G_dl/Gtopo.py`），每個 n 模擬 10,000–20,000 棵。〔推論，依程式模擬；不是 diplosim 本體輸出〕

| n（tumour clone 數） | 一條直線的比例 | truncal clone 有 2 個子節點 | 最大子節點數 | subclone 兩兩關係：兄弟／祖孫 odds |
|---|---|---|---|---|
| 3（目前固定設定） | 0.661 | 0.339 | 永遠 ≤ 2 | 0.50 |
| 5 | 0.139 | 0.563 | ≤ 2 | 0.73 |
| 8 | 0.004 | 0.708 | ≤ 2 | 1.04 |
| 12 | — | — | ≤ 2 | 1.45 |

讀法〔推論〕：
- clone 數一變，「直線 vs 分岔」的比例就大幅改變。樹形不是獨立參數，而是由 n 決定。
- 剪葉前是 Yule 形狀（`09` §6 已說明）；剪葉後，內部節點也是 clone，並出現單子節點的 linear 段。剪葉後的分布已不是任何標準樹模型（Yule、PDA、β-splitting），在本次搜尋範圍內沒找到對這種「Yule＋隨機剪葉」分布的理論分析。

## 2. CONIPHER／TRACERx 的原文理由

〔論文〕Frankell et al. 2023 Nature 616:525（TRACERx 421），Methods "Simulating tumour phylogenetic tree topology"：

- clone 數："selected uniformly at random, depending on the sample group, among the range {8, …, 30} … of clones observed in the TRACERx 421 cohort as well as in previous studies"。
- 拓樸："we simulated a random tree topology by first generating T as a full rooted binary tree with n leaves and then we iteratively removed random leaves until T only contained n nodes, corresponding to n ancestral and extant tumour clones."
- 理由："We adopted this approach because every tree with n nodes can be equivalently expanded and refined into a full binary tree"，引文 65 ＝ El-Kebir, Oesper, Acheson-Field, Raphael 2015 Bioinformatics 31:i62（AncesTree）。

評估〔推論〕：
- 這個理由說的是「表示能力」：任何樹都能細化成 binary。它沒有說抽樣分布要像真實腫瘤，也沒有引用任何真實樹形統計。
- 反方向不成立：從 binary 樹刪葉，得不到「一個節點 ≥ 3 個子節點」的樹。所以這個規則**覆蓋不到**多分岔樹，和原文理由的字面意思也不完全一致。
- 「previous studies」沒有具體列出是哪些研究（在 Methods 該段落內沒找到引文）。
- TRACERx 是 short-read multi-region bulk → clone 數依據屬背景，不可當驗證參考。

## 3. 其他常用模擬器／benchmark 的樹產生規則與理由

已在 `09` 寫過的（MACHINA、SISTEM、SMC-Het、Pairtree、PhyClone FS-CRP、MASCoTE）只補「理由」欄。

| 工具 | 樹規則 | 給的理由／引文 | 來源 |
|---|---|---|---|
| CONIPHER／TRACERx | Yule 式 binary＋隨機剪葉；n ∈ {8..30} | 「任何樹可細化成 binary」（El-Kebir 2015）；n 取自 TRACERx 421 | §2 |
| Pairtree（pearsim） | 每個新節點以 μ＝0.75 接在前一個節點，否則均勻接到已存在節點 | 主文只寫 "We designed the simulation process to generate realistic, diverse, and resolvable clone trees (see Supplementary Information)"；補充資料本次沒讀 | 〔程式〕`research/simulation_pipeline_research/upstream/pearsim/simulator.py:16-27`；〔論文〕Wintersinger 2022 Blood Cancer Discov, Methods "Selecting Comparison Methods and Generating Simulated Data"（PMC9780082） |
| PCAWG PhylogicSim500 | subclone 數 N：linear 從 {0,1,2,3,4}、branched 從 {2,3,4} 均勻抽；branched 一定有兩個兄弟 dominant clone，CCF 和為 1；CCF 間距 ≥ 0.1 | "we followed specific guidelines to ensure biologically realistic and heterogeneous data"；沒有引用樹形統計 | 〔論文〕Dentro 2021 Cell 184:2239, STAR Methods "Simulation of subclonally heterogeneous samples – PhylogicSim500"（https://discovery.ucl.ac.uk/id/eprint/10126268/1/1-s2.0-S0092867421002944-main.pdf） |
| PCAWG SimClone1000 | 965 samples，"grid design to cover the collection of scenarios encountered in the PCAWG samples"；設計刻意不公開 | 依 PCAWG 情境，未給樹形引文 | 〔論文〕同上，Methods S1。grid 細節在 `galder-max/SimClone1000`，本次沒讀程式 |
| SMC-Het | 51 棵人工設計 | 從真實腫瘤只取 subclone 數、CCF、branching/linear 關係等 5 項 | `11` 已引用 Supplementary Note 2 |
| SCITE | "random mutation trees with attachments uniformly, which allows for poly-clonal tree topologies"；跑時間用 "uniformly sampled trees" | 只為測方法一致性，沒聲稱像真實腫瘤 | 〔論文〕Jahn 2016 Genome Biol, "Accuracy of tree inference"（PMC4858868） |
| MACHINA `simulate` | 細胞 agent 生長（logistic、driver、遷移），可觀測突變組成 clone tree | 本次未查原文理由 | `09` §4.5 |
| SISTEM | clone agent 生長＋coalescent 解多分岔 | 本次未查原文理由 | `07_SISTEM.md` |
| OncoLib | 搜尋結果說是 Qi et al. 2019 的 C++ 模擬庫 | 在 Web 搜尋 "OncoLib El-Kebir tumor simulation" 內沒找到 repo 或原文，不判定 | — |
| CloneSim | 依 MEMORY 已排除（不輸出 bulk）；本次沒查樹規則 | — | — |

共通點〔推論〕：所有「數學規則」類（CONIPHER、Pairtree、PhylogicSim、SCITE）都沒有引用真實樹形分布當依據。只有 SMC-Het（人工照真實腫瘤摘要設計）和 agent 類（MACHINA、SISTEM）的樹形和生物有連結，但它們也沒拿生成的分布和真實樹比過（`09` §8 第 5 點已指出）。

## 4. 真實腫瘤的實證

### 4.1 linear vs branching、每個節點的子節點數

**可當參考（單細胞）：**
- **AML，Tapestri targeted scDNA（Morita 2020）**：123 人中 "68 (55%) showed linear clonal evolution, whereas 55 (45%) exhibited branching"；3 例有 convergent evolution；AML-38-001 一個 NPM1 founder 分成兩支，各支再分成多個 FLT3／KRAS／NRAS／PTPN11 clone，PDX "11 of 12 subclones were detected"。〔論文〕Nat Commun 11:5327, Results（PMC7577981）
  - 限制：只看 driver panel 上的突變，樹是 **driver mutation tree**，解析度受 panel 限制。〈1% 細胞的 subclone 作者說可能是 dropout／doublet 假象。〔論文〕同上
  - 對 diplosim 的意義〔推論〕：AML-38-001 的樹有一個節點下面接 3 個以上子 clone（多個 RAS／FLT3 平行 clone），diplosim 產生不出來。
- **AML／CH／MPN，Tapestri（Miles 2020）**：146 samples、123 人、740,529 cells；"AML is dominated by a small number of clones"；"most AML patients had one (75.6%; 65/86) or two (10.5%; 9/86) clones that accounted ≥30% of cells"；signaling 基因突變 "often occur more than once in distinct subclones"。作者也說 "transformation and therapeutic perturbations can alter clonal architecture in both a linear and branched manner"。〔論文〕Nature 587:477, Results（PMC7677169）
  - 每人 clone 數的分布只在圖 1C，本次沒有讀到數字。
- **小鼠 melanoma，long read（B01, 2026）**：23 個單細胞衍生 subline 做 ONT WGS，ScisTree 建樹，"consisted of 4 clades … representing 4 distinct subclonal populations"。〔論文〕Nat Commun, doi:10.1038/s41467-026-75172-9；repo `research/literature/papers/B01_melanoma_longread_2026/fulltext.md`。限制：小鼠細胞株，不是病人；樹是 inferred。
- **HG008（我們的實測）**：C_bio_evidence 已寫（3 層巢狀、4 個穩定群）。不重複。

**背景，不可當驗證參考（short-read bulk）：**
- PCAWG：用相鄰 SNV phasing 判斷兩個 subclone 關係，"two subclones are 3.11-fold more likely to have sibling than parent-child relationships (bootstrapped 95% CI [1.71; 7.50])"；TRACERx 100 為 2.86（[1.93; 5.07]）。作者說這是 branching 的下限。〔論文〕Dentro 2021 Cell, Results（同上 PDF）
  - 對照〔推論〕：diplosim 在 n＝3 時兄弟／祖孫 odds 0.50，n＝8 時 1.04（§1）。方向上 diplosim 偏 linear。但兩邊算法不同（PCAWG 只算 haploid 區、兩個 SNV 都在 subclone 的 read pair），不能直接比數字。

### 4.2 每個腫瘤的 clone 數，和解析度的關係

- **乳癌 TNBC，ACT 單細胞 CN（Minussi 2021）**：8 個腫瘤 "7–22 subclones … organized into 3–5 superclones"；作者明說 "the number of subclones we detected is an 'operational definition' and is dependent on the total number of cells that are sequenced, therefore likely representing an underestimate"。〔論文〕Nature 592:302, Results 與 Discussion（PMC8049101）
  - 意義〔推論〕：同一個腫瘤，看大群（superclone）是 3–5，看細群是 7–22。「幾個 clone」要先定義解析度。diplosim 固定 3 個 clone，接近「superclone」層級。
- **卵巢癌細胞株，DLP+（Laks 2019）**：OV2295 分成 9 個 clone，每個 62–145 cells；另一個資料 "34 clones comprising 14,703 cells"。〔論文〕Cell 179:1207, Results（PMC6912164）
- **AML（Miles 2020）**：多數病人 1–2 個 clone 佔 ≥30% 細胞（§4.1）。
- 背景，不可當驗證參考：TRACERx 100 "median of 5 per tumor (range, 2 to 15)" mutation cluster（repo `truth_evidence_2026-10-25/05_tracerx_citation_check.md` §4.1 已逐字核對）；PCAWG 95.1% 有 ≥1 subclone，但只對 >30% 細胞的 subclone 有檢定力。〔論文〕Dentro 2021

### 4.3 樹的平衡度（Colless／Sackin／J1）

- **DLP+ cell tree（sitka；Salehi et al.）**：補充說明原文 "All three trees from the three real data experiments are imbalanced relative to a Yule model"；"Unbalanced tree topologies appear and are expected in adapting populations"。多分岔先隨機解成二分 100 次再平均；算 Sackin、Colless、Beta。〔論文〕"Cancer phylogenetic tree inference at scale from 1000s of single cell genomes" Supplementary Text, "Tree shape statistics"（https://zenodo.org/records/8078323/files/supplemental_text.pdf）。C_bio_evidence 當時標「未核對」，本次已讀 PDF 原文核對。
  - 限制：這是 **cell tree**（每片葉是一顆細胞），不是 clone tree。只有 3 棵樹（SA535、SA501、OV2295），其中有 PDX 時序。
- **CRISPR lineage tracing（Gao & Feder 2025）**：J1 能偵測生長速率異質性，Sackin 在 lineage tracing 樹上 "loses most of its power"；在小鼠自發肺癌與肺癌、PDAC xenograft 找到 "widespread signals of growth rate heterogeneity"。〔論文〕"Detecting branching rate heterogeneity with tree balance statistics in lineage tracing trees"，doi:10.1101/2024.06.27.601073，Abstract（PMC11244928）。限制：小鼠、cell tree、只讀摘要。
- **Noble 2022 的 J1（混合資料）**：對 driver clone tree 算 J1，"Typical J1 values for both this model and the data are between 0 and 0.5"；非空間模型的 J1 "consistent with data for acute myeloid leukaemia"。資料 7 篇：AML 是 Morita 2020 的 scDNA（隨機 8 例），乳癌是 Minussi 2021，uveal melanoma 是 scRNA CN；其他是 multi-region bulk。〔論文〕Nat Ecol Evol 6:207, Results "Further analysis of tumour evolutionary modes" 與 Methods "Sequencing data"（PMC8825284）
  - 限制：圖 4a 沒有分開列每個資料集的數值，本次沒拿到可直接對照的單細胞 J1 數字。

## 5. 理論：birth–death 生長會給出什麼樹形

1. **Yule 形狀的條件。** 重建樹（去掉滅絕支）的形狀分布稱 Yule–Harding；它在「ranked tree 均勻」時出現；Aldous 1996 說明在 speciation／extinction 事件可交換（exchangeable）的一般條件下都成立，即使速率隨時間或物種數改變；Lambert & Stadler 2013 進一步寫出精確條件。〔論文〕Steel 2020 Theor Popul Biol 133:38（Lambert & Stadler 2013 評論），https://www.math.canterbury.ac.nz/~m.steel/Non_UC/files/research/lambert_stadler.pdf
   - 對腫瘤的意義〔推論〕：中性、細胞間可交換的 birth–death 生長（不論死亡率），隨機抽細胞建的 **cell tree** 形狀是 Yule。偏離 Yule（不平衡）代表有選擇、速率異質或空間效應；§4.3 的 sitka、lineage tracing 結果正是這種偏離。
2. **空間結構改變樹形。** Scott 2020 與 Noble 2022 已在 C_bio_evidence 摘要。本次補一句 Noble 原文：empty-space 模型 "leads to a more star-shaped or highly-branched phylogeny"；中性模型與沒有腺體結構的模型 "predict smaller or more variable tree balance values than the data for solid tumours"。〔論文〕Noble 2022, Results
   - "star-shaped" 代表一個節點有很多子節點，diplosim 的 ≤2 子節點限制排除了這種樹。〔推論〕
3. **Lewinsohn 2023（SDevo）**：BEAST2 的 state-dependent phylodynamic 模型，估周邊與中心細胞分裂速率差，和樹拓樸聯合推論。它是 cell-level 空間取樣樹，不是 clone tree 生成器；在全文關鍵字 balance、Colless、Sackin、Yule 內沒找到樹形統計結果。〔論文〕Nat Ecol Evol 7:581（PMC10089931）
4. **clone tree vs cell tree，加上偵測門檻。** 〔推論〕
   - clone tree 是把 cell tree 依「可偵測突變集合」合併的結果。合併時：(a) 沒有新突變或低於門檻的邊被收掉，造成多分岔；(b) 只有一個子代高於門檻時，留下單子節點的 linear 段。
   - 所以即使 cell tree 是 Yule，clone tree 也不必是 Yule；它的分布取決於突變率、生長模式與偵測門檻。
   - 在 Web 搜尋關鍵字 "shape of clone trees branching process detection threshold"、"birth-death reconstructed tree shape Yule"、本次讀過的 Noble、Scott、Lewinsohn 全文內，**沒找到** clone tree（不是 cell tree）在偵測門檻下的拓樸分布解析結果。Chkhaidze 2019 在 `09` §7 已看過，它的真值是細胞譜系，不是 clone tree。

## 6. diplosim 規則對照證據

| diplosim 特性 | 支持的證據 | 不支持的證據 | 判定〔推論〕 |
|---|---|---|---|
| 內部節點也是 clone、會有 linear 段 | AML 55% linear（Morita）；HG008 單細胞 3 層巢狀 | — | 有依據（形式上） |
| 每個節點 ≤ 2 子節點 | — | AML-38-001 多支平行 RAS／FLT3 clone（Morita）；signaling 突變在多個 subclone 重複出現（Miles）；Noble 的 star-shaped 模式 | 和單細胞觀察衝突；原作者理由也不覆蓋 |
| 剪葉前 Yule 形狀 | 中性 exchangeable 生長下 cell tree 是 Yule（理論） | sitka 3 棵 DLP+ cell tree 都比 Yule 不平衡；lineage tracing 普遍速率異質 | 只在中性條件下有理論依據；單細胞資料偏離 |
| n 固定（3），樹形由 n 決定 | superclone 層級 3–5（Minussi） | clone 數依解析度從 3–5 變 7–22；n 一變 linear 比例從 66% 掉到 <1% | n＝3 在 superclone 層級合理；樹形分布不是獨立依據 |
| 兄弟／祖孫比例 | — | 背景：PCAWG 3.11、TRACERx 2.86（偏 branching）；diplosim n＝3 是 0.50 | 背景資料方向不一致，但算法不同，不能當驗證 |

## 7. 這些證據能證明什麼、不能證明什麼

- 能證明：diplosim 的樹規則**沒有**以真實樹形分布為依據；原作者理由是組合學的；有單細胞觀察到 diplosim 產生不出的樹（≥3 子節點）。
- 不能證明：diplosim 的樹「錯」到會改變 haploclone 結論。目前只有 3 clone 設定，3 clone 時能出現的拓樸只有兩種（直線、一個分岔），≥3 子節點的樹根本需要 ≥4 個 clone。所以在現行 n＝3 下，「≤2 子節點」的限制還沒有真的排除掉任何 3-clone 樹形；只影響兩種樹形的比例（66:34）。〔推論〕
- 單細胞 cell tree 的不平衡不能直接套到 clone tree（C_bio_evidence 已提醒）。

## 8. 候選方案（帶到週會，不實作）

依 CLAUDE.md M1，列方案，不自己選。

| 方案 | 核心想法 | 改哪裡 | 優點 | 風險 | 怎麼驗證 | 目前傾向 |
|---|---|---|---|---|---|---|
| A. 不改，報告寫明 | 保留 CONIPHER 規則，在報告寫清楚「理由是組合學、≤2 子節點、n＝3 時 66% 直線」 | 只改報告文字 | 不動程式；和 CONIPHER 可比 | 審查者可能質疑樹形依據 | 無需新實驗 | 傾向（第 2 項任務目前只要求說清楚樹形怎麼來） |
| B. 枚舉所有小樹形 | n＝3、4 時直接列舉所有 rooted labelled 拓樸（含 ≥3 子節點），每種跑同樣多次 | 批次腳本指定樹（diplosim 若可吃外部樹） | 不依賴任何樹分布假設；結果按樹形分開報告，正好回應 P5／P6 | 棵數變多；需要確認 diplosim 能否吃給定樹 | 每種樹形分別報 clone 數找回、整棵樹完全正確比例 | 次要候選 |
| C. 換生成機制 | 改成 birth–death＋driver 或 CRP 類，讓多分岔可出現 | `topology.rs` | 樹形有生物機制 | 違反「一次只加一個機制」；樹分布仍無真實分布可對 | 和 HG008／單細胞樹比形狀 | 不建議（目前沒有可對照的真實 clone tree 分布） |

排除理由（C）：本次沒找到可當「目標分布」的單細胞 clone tree 拓樸統計，換機制也無法驗證更接近真實。〔推論〕

## 9. 查證範圍與失敗紀錄

- Europe PMC 全文 XML 讀過：PMC10115649（Frankell 2023）、PMC7577981（Morita 2020）、PMC7677169（Miles 2020）、PMC8049101（Minussi 2021）、PMC6912164（Laks 2019）、PMC9712114（Funnell 2022，未找到 clone 數或樹形統計的句子）、PMC9780082（Pairtree 2022）、PMC6956735（SMC-Het 2020）、PMC4858868（SCITE 2016）、PMC8825284（Noble 2022）、PMC10089931（Lewinsohn 2023）。
- PDF：Dentro 2021（UCL 典藏版）、sitka 補充說明（Zenodo 8078323）、Steel 2020 評論。
- 沒拿到全文：PMC7302056（Scott 2020，EPMC 無 XML；C_bio_evidence 已摘要）、PMC6103651（MACHINA，EPMC 無 XML）、PMC5811390（Cancer Res 2017 birth–death subclone 模擬，EPMC 無 XML，未引用）、PMC8054914（Dentro，改用 UCL PDF）。
- Pairtree 補充資料、SimClone1000 程式、OncoLib 原文沒讀。
- PTA 單細胞 SNV 系譜（HG008 以外）：本次沒有專門搜尋，沒有可報告的 clone tree 樹形統計。
- long read：除 B01（小鼠 melanoma subline）外，在 repo `research/literature/papers/` 的 summary 內沒找到 long-read 病人 clone tree 樹形統計。
- §1 數字是本檔 Python 重寫 `topology.rs` 的模擬，沒有跑 diplosim 本體；若要放報告，應用 diplosim 本體重跑確認。
