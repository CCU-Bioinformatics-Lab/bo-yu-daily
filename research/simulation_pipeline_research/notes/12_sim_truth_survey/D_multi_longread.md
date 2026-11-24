# D 組：多模態、read／molecule 層級、long read 建樹方法的模擬真值調查

調查日：2026-11-20。研究問題：各方法用模擬器產生了哪些真值與觀測，用哪些指標驗證重建的樹，每項真值被哪個指標用到。

標記規則：〔論文：位置〕＝論文正文或補充；〔程式：檔案:行號@commit〕＝我實際下載並讀過的程式；〔推論〕＝我的分析；〔摘要〕＝只讀到摘要或網頁轉述。repo 筆記指 `research/literature/papers/<ID>/summary.md`，引用時已回到 fulltext 核對過的段落才標〔論文〕。

下載檔（PDF／程式）都在 `/tmp/claude-1024/-bip8-disk-boyu114-main-work/c4e4cb81-a84b-4f6c-9572-367b3dbc3cab/scratchpad/sim_truth_survey/dl_multi/`。

---

## 0. 總表

| 方法 | 模擬器 | 模擬器輸出的真值 | 觀測（輸入給方法） | 評估指標（用到的真值） | 證據層級 |
|---|---|---|---|---|---|
| BitPhylogeny (2015) | 自寫，論文沒給模擬程式連結；Bitbucket 404，GitHub `keyuan/bitphyloR` 是通用 TSSB 套件，沒有模擬腳本 | 5 種手繪樹（含 clone 頻率）、每筆 pattern→clone、每個 clone 的 marker 0/1 profile | 2,000 筆 8 位點 0/1 pattern（read 或 cell），每位點翻轉錯誤 0–5% | V-measure（pattern→clone）；最大樹深、clone 數；consensus node-based shortest path distance（pattern 在樹上的兩兩路徑距離） | 論文全文 |
| PhylEx (2023) | 自寫 C++ `PhylEx/simulation/`，commit `83f4654` | 樹（newick）、SNV→node、每 node 的 cellular prevalence φ 與 clone fraction η、cell→node、每 clone 的 CN（birth-death）、SNV 的 variant copy 數、Beta-Binomial 參數、cluster label | bulk `b,d,major_cn,minor_cn`（CN 刻意取整、不準）；scRNA 每 cell 每 locus 的 alt/total | V-measure、ARI、AMI（SNV→clone）；ancestral reconstruction error（SNV pair 祖先矩陣 L1）；expected loss（每 cell 的 SNV 突變狀態） | 論文＋補充＋程式 |
| Canopy2 (2025) | 自寫 R `simulate_data()`，commit `0241106` | 樹（ape phylo，固定 ladder Newick）、SNV→edge、Z（SNV×clone 0/1）、Ps（cell→clone）、Pb（bulk sample 的 clone 比例） | bulk Rb/Xb、sc Rs/Xs、基因表現 G | ARE(Z)、ARE(Ps)、ARE(Pb)：clone 欄排列後最小 L1，換成百分比；另報「Z 完全正確」的次數 | 論文 PMC 全文＋程式 |
| TUSV-int (2025) | 自寫（沿用 TUSV／TUSV-ext 系列）；repo `CMUSchwartzLab/TUSV-INT` `62cc452` 只放範例資料，按關鍵字沒找到模擬腳本 | 真值樹、clone 頻率 U、clone 的 SNV／SV／CNA copy 數 C | bulk VCF（SNV、SV、CNA 的 read count）、scRNA clone 的 allele-specific CN | RMSE(U)、RMSE(C_SNV)、RMSE(C_SV) | 期刊 PMC 全文＋bioRxiv |
| Sc-TUSV-ext (2023 預印本；2025 期刊版未取得) | 自寫；repo `af4b186` 沒有模擬腳本 | 隨機二元樹、cell→clone Z、clone 的 SNV／SV／CNA | 每 cell 的 SNV（0/1，翻轉錯誤）、SV、allele-specific CNA | RMSE（SNV 指派）、normalized RF、CASet、ARI（cell 分群） | bioRxiv 預印本 |
| PACTION (2022) | 自寫 `PACTION/src/simulation.py`，commit `b798f0f` | 整合後的 clone tree T、clone 集合 Π、比例 U，以及 SNV tree T1、CNA tree T2 | 帶噪音的 U1、U2（＋T1、T2）；**沒有 read** | clone recall；parent-child distance（邊集合的對稱差） | 論文 PMC 全文＋程式 |
| B04 Sakamoto 2022 肺癌 long read | **沒有模擬**（fulltext 與 58 頁補充都沒有 “simul”） | — | 真實 ONT＋short read | 驗證靠 long-read pair 順序＋S8、S20 scDNA 的局部佐證 | 論文＋補充 |
| B10 Haga 2023 肺腺癌 stepwise | **沒有模擬** | — | 真實 short＋long read | 92 對 long-read 可排序 SNV pair 對 PyClone 分群做一致性檢查 | 論文全文 |
| B01 Liu 2026 melanoma sublines | 有 pseudo-bulk「模擬」，但只用來評 **variant caller**，不評樹 | 每個 pseudo-bulk 的 variant truth = TreeHarmonizer placed variants | 合併的 ONT reads | caller precision／recall；樹本身沒有模擬驗證 | 論文全文 |
| Treeomics (2017) | 自寫 continuous-time multi-type branching process；程式沒找到，只公開模擬輸出 `reiterlab/treeomics/insilico_data` @`913d047` | 真實轉移樹、mutation matrix（祖先關係） | 多樣本 bulk 的 mutant reads／coverage | branching error（coalescent 事件漏掉的比例）；mutation matrix error score | 論文 PMC 全文 |
| LongPhase-S (2025)、LongPhase-TO (2026) | 真實 BAM 降採樣後和 normal 混合；沒有 clone | 名目 purity；SEQC2 等 truth set；read haplotag 參考（間接） | 混合 BAM | purity MAE／RMSE、haplotag precision／recall、variant F1 | 只讀網頁轉述〔摘要〕；**不推樹** |

### 一句話結論

- 在本組 11 個來源裡，**沒有一個模擬器輸出 read→haplotype（HP1／HP2）或 phase 真值後拿去評一棵 clone tree**。BitPhylogeny 唯一把「整條 read 的 pattern→clone」當真值，但沒有 haplotype、CN、depth。〔推論，依下列各節〕
- 用到「完整樹」的指標只有：BitPhylogeny 的樹距離、Sc-TUSV-ext 的 RF／CASet、PACTION 的 parent-child distance、Treeomics 的 branching error。其餘只比 SNV→clone、ancestral pair 矩陣、clone 比例或 copy 數。PhylEx、Canopy2、TUSV-int 都沒有報「整棵樹完全正確」的比例（Canopy2 報的是 Z 完全正確次數）。
- 三篇 long read 實證論文（B04、B10、B01）都沒有模擬樹。它們的「驗證」是 long-read pair 順序和 bulk 分群的一致性，或 scDNA 局部佐證。

---

## 1. BitPhylogeny（Yuan, Sakoparnig, Markowetz, Beerenwinkel；Genome Biol 2015）

1. **模擬器**：自寫。論文沒有給模擬程式。〔論文：`M08/fulltext.md` L46〕Code 連結 `bitbucket.org/ke_yuan/bitphylogeny` 在 2026-10-19 回 404〔repo 筆記〕。GitHub `keyuan/bitphyloR`（commit `d9c5c00`，2016-03-18）只有通用 TSSB（`R/tssb.R`、`R/node_normal.R`、`inst/BinaryDataMixture.R`），沒有論文的 5 棵樹或模擬腳本〔程式：repo tree@d9c5c00，用 `sim` 關鍵字沒找到〕。另有第三方 fork `kritdass/bitphylogeny`、`rasakereh/bitphylogeny`，沒讀。
2. **樹與規模**：5 棵依 Navin & Hicks 演化模式手設的樹：monoclonal（2 clone：root＝健康細胞＋1 個腫瘤 clone）、polyclonal-low（仿 Sottoriva 手繪樹）、polyclonal-medium（再加一層 5 個 clone，頻率 0.03×3、0.02×2）、polyclonal-high（18 clone，多數約 0.02）、mutator（星狀）。每棵 8 個 marker 位點、2,000 筆觀測。噪音：每個位點以固定機率 0、0.01、0.02、0.05 翻轉。沒有 depth、CN、purity。〔論文：L45–46〕
3. **真值**：樹形與每個 clone 的頻率（Sankey 圖）；每筆觀測→clone 的標籤（V-measure 需要）；每個 clone 的 marker profile（clone 參數）。〔論文：L44–46、L137〕
4. **觀測**：2,000 筆 8 維 0/1 pattern；每筆代表一條 read（methylation）或一個 cell。〔論文：L46；repo 筆記〕
5. **指標**：
   - V-measure：比較 MPEAR 摘要的 pattern 分群與真實 clone 標籤（homogeneity 與 completeness 的調和平均）。用到 pattern→clone 真值。〔論文：L49、L137〕
   - 最大樹深與 clone 數：和真樹比。用到真樹。〔論文：L52〕
   - consensus node-based shortest path distance：取真樹與所有推論樹都有的 marker，算每對在樹上的最短路徑距離矩陣，取下三角，與真值的絕對差總和。用到真樹＋pattern 在樹上的位置。〔論文：L140〕
   - 有比較整棵樹（距離），但沒有報「完全重建成功率」。
6. **真實資料**：Sottoriva 大腸癌 methylation 與 Hou 2012 MPN 58 cells 都**沒有真值樹**；MPN 只檢查 bulk normal 落在 root、bulk tumor 落在最進展 clone。〔論文：L66、L71–73〕
7. **haplotype／read 層真值**：「整條 read 來自一個 clone」就是模型與模擬的單位，所以 pattern→clone 是唯一的 read 層真值。沒有 haplotype、沒有 phase、沒有 copy 數。〔論文：L92–99〕〔推論〕

## 2. PhylEx（Jun … Roth, Lagergren；Nat Commun 2023）

1. **模擬器**：自寫 C++，`github.com/junseonghwan/PhylEx` 的 `simulation/`（`main.cpp`、`simul_data.cpp`），commit `83f46544`。論文 Code availability 指 `PhylExAnalysis` 與 Zenodo；模擬資料在 Zenodo 10.5281/zenodo.4950446。〔論文：p.14〕〔程式：simulation/main.cpp@83f4654〕
2. **樹與規模**：
   - Binary：root＝非惡性祖先，只有一個 progenitor child（φ=0.5），每個 node 兩個 child，各取 parent 剩餘 clone fraction 的一半；最大深度 3、最小 prevalence 0.05 → 8 個 node，有兩對 clone 的 prevalence 相同（0.125、0.0625），刻意讓 VAF 難分。Multifurcating：每個 node 的 child 數從 {1,2,3,4} 隨機抽。另有 linear tree（Suppl Fig 8i）。〔論文：Suppl Note 2 p.1–2〕
   - 100 SNV／replicate、20 replicates；cell 數 100–400（Fig. 2）；bulk depth `d ~ Poisson(1000·D̄/2)`。示意例：100 SNV、20 cells、cherry tree、沒有 CNA。〔論文：Fig.2 圖說 p.4；Suppl p.2–3；p.3〕
   - CN：birth-death process（birth 1、death 0.2、max CN 10）。SNV 所在 node 前用 P1（至少保留 1 copy），之後用 P0 演化；各 clone CN 依 η 加權平均後取整，當作 major／minor 輸入，**刻意不準**。〔論文：Suppl Note 2 p.2〕
   - scRNA：每個 cell 先指派 clone，隨機選表現的 SNV，depth ~ Poisson(e0)；bi-allelic 機率 0.2，否則 Beta-Binomial(0.01,0.01)（單等位 burst）；沒帶突變時 Beta-Binomial(ε=0.01)。〔論文：Suppl p.2〕〔程式：simul_data.cpp:442–467@83f4654〕
   - SNV→node 為非 root node 均勻抽〔程式：simul_data.cpp:147、296〕；cell→clone 在非空 node 均勻抽〔程式：simul_data.cpp:379〕。
3. **真值**（模擬器實際寫出的檔）〔程式：main.cpp:229–277；src/data_util.cpp@83f4654〕：
   - `tree.newick`（樹）〔data_util.cpp:358〕
   - `datum2node.tsv`（SNV→node）〔:349〕、`cluster_labels.txt`（SNV 群標籤）〔main.cpp:277〕
   - `cellular_prev.csv`、`clone_freq.csv`、`node2cellular_prev.csv`（每 SNV／node 的 φ、η）〔:331、:340、:363〕
   - `cell2node.txt`（cell→clone）〔:301〕
   - `genotype_ssm.txt`（每 SNV 的 total CN）〔main.cpp:230〕、`cts_cn_profile.txt`（取整前的連續 CN）〔data_util.cpp:213〕
   - `beta_binom_hp.csv`（每 locus 的 α、β）〔:258〕
   - `log_lik_bulk.txt`、`log_lik_sc.txt`（真參數下的 log-likelihood）〔main.cpp:270–271〕
4. **觀測**：`simul_ssm.txt`（ID, b, d, major_cn, minor_cn）〔data_util.cpp:230〕；`simul_sc.txt`（ID, Cell, a, d）〔:273–291〕。比較方法另吃 TitanCNA／Falcon 的 CN。〔論文：Suppl Note 3〕
5. **指標**〔論文：Methods「Evaluation metrics」p.13，Eq.14–16〕：
   - V-measure、ARI、AMI（scikit-learn 0.23.1）：SNV 分群 vs `datum2node`。
   - Ancestral reconstruction error：N×N 祖先矩陣 A（SNV i 所在 node 是 j 所在 node 的祖先則 1），`AE = Σ_{unique pairs} |A*_ij − A_ij|`。用到樹＋SNV→node。這是 pair 層級，**不是**整棵樹是否正確。
   - Expected loss：每個 cell 的真突變狀態向量 μ_c（由 cell→node＋SNV→node＋樹導出）與預測的差異數，對 cell 指派邊際化（Eq.15–16）。用到 cell→clone 真值。
   - 沒有報整棵樹完全一致的比例。〔推論：Methods 只定義上列指標〕
6. **真實資料**：HGSOC OV2295 以 DLP scDNA clonal tree 當參考（67 SNV、360 cells）；HER2+ 乳癌沒有真值。〔論文：p.4–8、Table 1〕
7. **haplotype／read 層真值**：沒有。bulk 只有 major／minor，SNV 的 variant copy 數（`Y`，Binomial 抽）在模擬器內部有，但只輸出 total CN 與 major／minor，不輸出 HP 身分。〔論文：Suppl Note 2 p.2〕〔程式：data_util.cpp:224–248〕

## 3. Canopy2（Weideman, Wang, Ibrahim, Jiang；Stat Biosci 2025 online，2026 卷期）

DOI 10.1007/s12561-024-09466-1，PMC12904911。〔論文〕

1. **模擬器**：自寫 R 函式 `simulate_data()`，`github.com/annweideman/canopy2` commit `0241106`。論文明說細節看此函式。〔論文：Simulation Studies〕〔程式：R/simulate_data.R@0241106〕
2. **樹與規模**：
   - 樹：以 Newick `(1,(2,(3,…K)))` 建 ladder 形 `ape::phylo`，clone 是葉。〔程式：simulate_data.R:255–258〕SNV 均勻放到 normal 邊以外的邊上；若兩個 clone 的 Z 欄完全相同就重抽。〔程式：initialsnv.R；simulate_data.R:268〕論文說有改變「bifurcation」的實驗，但這個函式只產生固定 ladder Newick；分支差異來自 SNV 落在哪些邊〔推論〕。
   - Pb ~ Dirichlet(1/K)，Ps ~ Multinomial(1, 1/K)（每 cell 一個 clone）。〔程式：simulate_data.R:277、283〕
   - bulk：depth ~ Uniform(b.mindepth, b.maxdepth)，alt ~ Binomial(depth, max(Z·Pb/2, 0.01))。〔程式：simulate_data.R:291–301〕
   - sc：depth ~ Uniform；帶突變時 alt ~ Binomial(depth, Beta(α,β))，否則 Binomial(depth, ε~Beta(κ,τ))。表現量 G ~ Beta-Poisson。〔程式：simulate_data.R:306–336〕
   - 預設情境：N=50 cells、K=4、M=K+2=6 mutations、T=4 bulk samples、bulk depth 30–50×、ε=0.001；變 mutation 數（×2、×3）、subclone 數、cell 數（最少 30）、bulk 數（2–6）、三種 burst 等級；每情境 100 seeds。〔論文：Fig. 4 圖說〕
3. **真值**：`true.tree`（含 `edge`、`snv`（SNV→edge）、`Z`、`Pb`、`Ps`）。〔程式：simulate_data.R:340〕沒有 CN（模型假設二倍體，`Z·Pb/2`）。
4. **觀測**：Rb、Xb（bulk alt／total）、Rs、Xs（sc alt／total）、G。〔程式：simulate_data.R:340〕
5. **指標**：Absolute Reconstruction Error（ARE），Z、Ps、Pb 各一個：對 clone 欄做所有排列，取 `Σ|truth − inferred|` 最小值；欄數不同時每多一欄加 M；最後除以較大矩陣的元素數 ×100。〔程式：distance_metric_fun.R:67–115、error_z.R@0241106〕〔論文：Algorithm 3〕
   - ARE(Z) 用到 Z 真值（SNV×clone 的帶突變矩陣）；ARE(Ps) 用 cell→clone；ARE(Pb) 用 bulk 比例。
   - 另報「Z 完全正確」次數，例如 30 cells 時 Canopy2 254／300、Canopy 129／300。Z 決定 clone genotype，但**不是**直接比樹的邊。〔論文：Number of Single Cells〕〔推論〕
6. **真實資料**：乳癌 BC03、BC07 與 GBM9、GBM10（bulk WES＋scRNA）；沒有真值樹。〔論文：Appendix E Table 3–4〕
7. **haplotype／read 層真值**：沒有。〔程式：simulate_data.R 全檔〕

## 4. TUSV-int（Bristy … Schwartz；Bioinformatics Advances 2025, vbaf234）

PMC12571511；預印本 10.1101/2025.01.24.634791。〔論文〕

1. **模擬器**：自寫，延續 TUSV（Eaton 2018）／TUSV-ext（Fu 2022）的模擬流程。repo `CMUSchwartzLab/TUSV-INT` commit `62cc452` 只有 `simulation_data/input`（2 個 VCF＋`C_scRNA_CNVs.tsv`）與一次執行的 `output`（A、C、U、T.dot 等），按 `sim|gen` 關鍵字只找到 `help/generate_matrices.py`，沒有模擬腳本。TUSV-ext repo `69e24de` 的 `simulation_data/experiment_*/README.md` 列出參數（num_leaves、read_depth 100、read_len 300、mut_types…），也沒有腳本。〔程式：repo tree@62cc452、@69e24de〕論文說模擬細節在 Supplementary，我沒取得補充檔。
2. **樹與規模**：每個模擬＝一位病人、2 個 bulk sample、chr1–2。clone 頻率隨機；SNV 位置均勻；SV 長度 ~ Poisson(5,745,000 bp)（TCGA-BRCA 平均）；擴增：倒位：刪除：轉位＝2:1:2:1。segment read count ~ Poisson(50)，變異 read ~ Binomial(VAF)。scRNA：每個 segment 3–6 個基因，transcript count ~ Poisson(50)，平均並正規化成 allele-specific CN。變 clone 數 n∈{3,5,7,9}、SNV 數、bulk sample 數；80 SV、40 SNV。〔論文：預印本 Results「Evaluation with simulated data」p.6；期刊 3.1〕
3. **真值**：「known ground-truth tumor phylogenies, mutation rates, clonal populations, and their frequencies」：樹 T、clone 頻率 U、clone 的變異 copy 數矩陣 C（SNV、SV、CNA）。〔論文：期刊 3.1〕輸出格式對照 repo `output/`：T.dot、U.tsv、C.tsv、W.tsv（變異→邊）、M.tsv（DNA clone→RNA clone）。〔程式：simulation_data/output@62cc452〕
4. **觀測**：bulk VCF（SNV、SV breakpoint、CNA 的 read count）；scRNA clone 的 allele-specific CN 表（不是 per-cell read）。Canopy2 對照組另給以 clonal BAF 產生的 120× sc read count。〔論文：期刊 Results 前段〕
5. **指標**：RMSE(U)、RMSE(C_SV)、RMSE(C_SNV)，Fig. 1 a–h。用到 U、C 真值。**沒有比樹形**（期刊版與預印本 Results 沒有 RF／tree distance）。〔論文：Fig. 1 圖說〕
6. **真實資料**：Chung 2017 乳癌 BC03；沒有真值，只說和 Canopy2 的 4-clone 結果一致，算「間接支持」。〔論文：3.2〕
7. **haplotype／read 層真值**：沒有 read 層。SNV／SV 指派到「first allele」的 D 矩陣是**模型變數**，論文沒說模擬器輸出 allele 真值，也沒有評它。〔論文：2.2.5、Table 1〕

## 5. Sc-TUSV-ext（Bristy … Schwartz；bioRxiv 2023.12.07.570724）

注意：我取得的是 2023-12-08 預印本（作者網頁 PDF）。任務寫 2025；2025 期刊版在本次沒有取得，以下全依預印本。

1. **模擬器**：自寫；repo `CMUSchwartzLab/Sc-TUSV-ext` commit `af4b186` 只有 `example/` 與 `help/generate_matrices.py`，沒找到模擬腳本。〔程式：repo tree@af4b186〕
2. **樹與規模**：隨機二元樹，n 個 node；先給每個 clone 一列 SNV／SV／CNA，再隨機擾動 CN profile 產生其餘 cell，得到 cell→clone 矩陣 Z。chr1–2；SNV 位置均勻；SV 長度 ~ Poisson(5,745,000)；CNA 類型比 2:1:2:1；segment read ~ Poisson(50)，variant read ~ Binomial(VAF)。預設 5 clone、100 cells、100 SNV、100 SV；噪音：SNV 0/1 翻轉 x%，CNA 2x%（x∈{0,2,4}）。變 clone 數 {3,5,7}、SNV {25,50,100}、cell {20,50,100}，每情境 5 次。〔論文：預印本 3.1–3.5 p.8–10〕
3. **真值**：真 clonal phylogeny、cell→clone（Z）、每 clone 的 SNV／SV／CNA。〔論文：3.1〕
4. **觀測**：每個 cell 的 SNV（二元，加翻轉錯誤）、SV、allele-specific CNA；方法內部先以 MEDICC2 距離分群。〔論文：3.1–3.2、2.2〕
5. **指標**：
   - RMSE of estimated SNVs（vs SCARLET；SCARLET 還被餵了真樹）。用到 clone 的 SNV 真值。
   - normalized RF distance（vs MEDICC2；先把 cell 換成 clone 標籤，再把 clone 都轉成葉）。用到真樹。
   - CASet distance（DiNardo 2020）：用到真樹與突變→node；預印本說所有錯誤等級 CASet=0。
   - ARI：cell 分群 vs 真 Z。
   〔論文：3.1–3.5、Fig. 2 圖說〕
   - 有比較整棵樹（RF、CASet）。
6. **真實資料**：Funnell 2022 HGSC DG1134（133 cells）；和原論文 clone 比 ARI 最高 0.27，不是真值樹。〔論文：3.6〕
7. **haplotype／read 層真值**：沒有 read；CNA 是 allele-specific，但 allele 是模型的兩條，不是 germline HP 觀測。〔論文：2.x〕〔推論〕

## 6. PACTION（Sashittal, Zhang, … El-Kebir；Algorithms Mol Biol 2022）

PMC8919608。

1. **模擬器**：自寫 `github.com/elkebir-group/PACTION/src/simulation.py`，commit `b798f0f`；Snakefile 在 `data/simulations/`。〔程式：src/simulation.py@b798f0f〕
2. **樹與規模**：growing random network：root＝normal clone (1,1)，每次加新 vertex、parent 均勻抽；每條邊標一個 SNV 或 CNA 事件；DFS 給 clone 標籤。把同 SNV-clone 的 vertex 合併得 T1，同 CNA-clone 合併得 T2。U ~ Dirichlet(1)；噪音：和第二次 Dirichlet 抽樣以 h 混合。n1, n2 ∈ {3,5,8}、m ∈ {1,2,5}、h ∈ {0,0.05,0.1,0.15}，每組 10 次，共 360 例。**沒有 read、沒有 depth**。〔論文：Results「Simulations」〕
3. **真值**：整合 clone tree T（`_clone_tree.tsv`）、clone 表（`_clone.out`）、T1、T2（`_snv_tree.csv`、`_cna_tree.csv`）、無噪音比例（`_snv.csv`、`_cna.csv`）。〔程式：simulation.py:91–107〕
4. **觀測**：帶噪音的 U1、U2（`_snv_noisy.csv`、`_cna_noisy.csv`）〔程式：simulation.py:117–118〕，PCTI 模式再加 T1、T2。
5. **指標**：clone recall `|Π∩Π*|/|Π*|`（用 clone 集合真值）；parent-child distance `|E(T)△E(T*)|/|E(T)∪E(T*)|`（用整合樹真值，比整棵樹的邊）。另用 SPRUCE 列舉 h=0 的解數。〔論文：Results〕
6. **真實資料**：Gundem 2015 前列腺癌 10 人 49 樣本；沒有真值，和原作者手動結果比。〔論文〕
7. **haplotype／read 層真值**：沒有。〔程式：simulation.py 全檔〕方法本身是「整合已推出的 SNV 樹與 CNA 樹」，不吃 read。

## 7. B04 Sakamoto 2022 肺癌 long-read phasing（Nat Commun 13:3464）

1. **模擬器**：**沒有模擬**。在 `B04/fulltext.md` 與 `supplement.txt` 用 “simul” 搜尋，只有 “simultaneously”。驗證靠 long-read pair 順序與 scDNA。〔論文：全文 grep〕
2. —（真實資料：20 位 NSCLC，ONT PromethION＋short read；S8、S20 有 10x scDNA，QC 後 138、376 cells）〔repo 筆記，Table S7 p.48〕
3. **真值**：無模擬真值。
4. **觀測**：真實 ONT 單分子同時覆蓋兩個 somatic SNV 的 read（single／double mutant 型態）；short-read VAF＋FACETS CN → PyClone-VI → ClonEvol。〔論文：p.6–7、p.15〕
5. **「指標」**：沒有定量樹指標。20 例平均每例 69 對（0–649）可排序的 mutation pair；44 對被 bulk 分到不同 clone（Table S6）。S14 的 ClonEvol 同時有 branched 與 linear 模型，作者因 C-2→C-3 的兩對 mutation 順序被 long read 直接支持而選 linear。〔論文：fulltext L335–353；Suppl Fig S9 Note p.20〕
6. **真實資料驗證**：scDNA 能覆蓋的 long-read 順序 pair 在 S8、S20 只有 2、13 對；CN 分群樹不是 SNV 演化樹。〔repo 筆記：Suppl p.26〕
7. **haplotype／read 層「真值」**：沒有真值。read 的 HP 來自 WhatsHap 1.0 haplotag；SNV→HP 規則：一條 HP ≥3 條帶突變 read、另一條 ≤1。〔論文：p.15〕作者說距離超過 read 長度的 somatic 關係沒分析。〔論文：p.6〕

## 8. B10 Haga 2023 肺腺癌 stepwise（Nat Commun 14:8375）

1. **模擬器**：**沒有模擬**（`B10/fulltext.md` 中 “simul” 0 次）。
2–4. 真實資料：76 例；ONT 平均 24×、N50 24 kb；PyClone-VI（`-c 40 -d beta-binomial -r 10`）＋FACETS＋ClonEvol 0.99.11。〔論文：Results、Methods L151〕
5. **「指標」**：long read 直接解出順序的 SNV pair 共 92 對（另一處寫 94 對，Fig. 7e／Suppl S13b）；其中 61 對被 PyClone 放在同一 clone，31 對放在不同 clone，再分「與 long read 一致／不一致」（Fig. 8b）。這是 pair 層級的一致性，沒有樹真值。〔論文：L69、L73–74〕
6. 真實資料：TSU-01 有兩個候選 clone 結構，作者說 short read 無法分辨，需要更深 long read。〔論文：L75〕
7. haplotype：同 B04 系列的 haplotag；沒有真值。〔推論〕

## 9. B01 Liu 2026 melanoma sublines（Nat Commun 17:8740）

1. **模擬器**：有「pseudo-bulk simulation」：把 23 個 subline 的 reads 全部合併成 1 個樣本，或依 4 個主 clade 合併成 4 個樣本。〔論文：Methods「Benchmarking using pseudo-bulk simulations」p.17〕**用途是評 variant caller，不評樹。**
2. 樹本身：ScisTree 對 10,862 個 SNV 搜尋 5,600 棵候選，取最高 likelihood；沒有模擬驗證。〔repo 筆記：p.12–13〕
3. **真值**：每個 pseudo-bulk 的 benchmarking variant set ＝ TreeHarmonizer placed variants；unplaced 的排除。這個「真值」本身來自推出的樹。〔論文：p.17〕
4. **觀測**：合併的 ONT R10.4 reads（BAM）。〔論文：p.17〕
5. **指標**：DeepSomatic、ClairS、DeepVariant、Clair3 的 precision／recall；clone 越多 recall 越低。〔論文：Fig. 7、p.17〕
6. 真實資料：SKY karyotype 驗 CNA；bWES 對照 SNV。〔論文：p.17–18〕
7. haplotype：鼠株 inbred，germline phasing 不可用，Wakhan unphased mode；pseudo-bulk 中 ClairS 用 Margin＋WhatsHap haplotag。沒有 haplotype 真值。〔repo 筆記 p.12；論文 p.17〕

## 10. Treeomics（Reiter … Nowak；Nat Commun 2017）

PMC5290319，DOI 10.1038/ncomms14114。

1. **模擬器**：自寫 stochastic continuous-time multi-type branching process。只公開模擬輸出：`reiterlab/treeomics/insilico_data/`（`*_coverage.tar.gz`、`*_mutant_reads.tar.gz`、`*_mutation_matrix.tar.gz`），commit `913d047`。repo tree 用 `simul` 關鍵字沒找到模擬程式。〔論文：Methods「In silico benchmarking」〕〔程式：repo tree@913d047〕
2. **樹與規模**：b=0.16、d=0.1555、轉移機率 q=1e-9；每次分裂 SNV 機率 u=0.145、CNV 0.1%；中性；m 個轉移長到 1e8 細胞停止；可 reseeding；每個轉移取 1e6 細胞為一個樣本。purity 15–95%（5 級）、depth 負二項平均 25–800×（6 級）、錯誤率 0.5%；只輸出 VAF ≥5% 且 ≥4 條 alt read 的位點。共 90,000 棵、180 種組合。〔論文：Methods〕
3. **真值**：轉移之間的真 coalescent 樹；founder／parsimony-informative／private 突變的分類；mutation matrix（突變 i 是否為 j 的祖先）。〔論文：Fig. 3a、Methods〕
4. **觀測**：每個樣本每個位點的 mutant reads 與 coverage。〔論文：Methods〕
5. **指標**：
   - branching error：真 coalescent 事件中被漏掉的比例。用真樹（樣本層級）。
   - mutation matrix error score：k×k 祖先矩陣，同邊的 pair 設 0.5，和推論矩陣比後正規化。用突變→分支真值。
   〔論文：Methods〕
6. 真實資料：胰臟癌 autopsy 等；沒有真值樹，以 bootstrap 值呈現。〔論文：Fig. 2〕
7. haplotype／read 層：沒有。〔論文〕

## 11. 其他 2023–2026 long read／phasing 方法（自行搜尋）

搜尋範圍：WebSearch（extended）一次，關鍵字「long-read tumor clonal phylogeny phasing simulation read-level co-occurrence 2024 2025」；加上 repo 既有 `longread_tree_search_2026-10-19/summary.md` 與 `methods_survey` 邊界節。

- **LongPhase-S（bioRxiv 2025.11.20.689492）**：用真實 tumor／normal BAM 降採樣混合（purity 1.0–0.2，tumor 50×、normal 25×）。真值：名目 purity、SEQC2 等 variant truth set、依 flanking germline variant 給的 read haplotag 參考（作者說 fully resolved somatic haplotype 不存在）。沒有 clone、**不推樹**。〔摘要：WebFetch 轉述，未自己讀全文〕
- **LongPhase-TO（bioRxiv 2026.09.14.751225）**：同樣是 in silico 混合，50× 固定，五個 tumor fraction；真值為達成的混合比例、truth set、HCC1395 的 CytoScan LOH。沒有 clone、**不推樹**。〔摘要：WebFetch 只讀前 100k 字元〕
- **OncoPhase、Demeulemeester 2022、TreeHarmonizer、Severus／Wakhan**：repo `methods_survey` 邊界節把它們列為「估 prevalence、檢驗 ISA、放置到既有樹、或 SV／CN calling」，不推樹〔repo：methods_survey「邊界與近似」〕。本次沒有再查它們的模擬設計。
- 在上述來源與關鍵字內，**沒找到** 2023–2026 年用 long read／phasing／同 read 共現推 clone tree、並有模擬驗證的方法。

---

## 12. 跨方法觀察（對本研究的意義，皆為〔推論〕）

1. **真值清單的交集**：樹、突變→clone、clone 比例（prevalence 或 sample proportion）幾乎都有；cell→clone 只有 sc 方法有；read→clone 只有 BitPhylogeny；**read→haplotype、SNV→HP、同 read 共現的真實來源，在本組沒有任何模擬器輸出**。diplosim 若輸出 SNV→HP 與（未來）read 來源，是本組文獻沒有的真值欄位。
2. **指標和真值的對應**：
   - 只用 SNV→clone：V-measure／ARI／AMI（BitPhylogeny、PhylEx）、ARE(Z)（Canopy2）、RMSE(C_SNV)（TUSV 系列）。
   - 用 SNV→clone＋樹（pair 層級）：ancestral reconstruction error（PhylEx）、mutation matrix error（Treeomics）、CASet（Sc-TUSV-ext）。
   - 直接比整棵樹：RF（Sc-TUSV-ext）、parent-child distance（PACTION）、branching error（Treeomics）、consensus shortest path（BitPhylogeny）。
   - 「整棵樹完全正確」的比例：只有 PACTION 的「median parent-child distance = 0」與 Canopy2 的「Z 完全正確次數」接近；其他都只報平均誤差。
3. **噪音模型**：BitPhylogeny、Sc-TUSV-ext 用 0/1 翻轉；PhylEx、Canopy2 用 Poisson／Uniform depth＋Binomial／Beta-Binomial；PACTION 在比例上加 Dirichlet 噪音；Treeomics 用負二項 depth＋0.5% 錯誤。都沒有 read 長度、phasing 或 HP 噪音。
4. **long read 實證論文**（B04、B10、B01）都把 long read 當**局部順序證據**或 caller 輸入，沒有一篇有模擬的已知樹。B04 S14 的 branched→linear 選擇是唯一「long read 改變 topology」的例子，但是個案、沒有真值。

## 13. 未完成與限制

- Sc-TUSV-ext 的 2025 期刊版沒取得；TUSV-int 的 Supplementary（模擬細節）沒讀。
- BitPhylogeny 的 Additional file 1（Fig. S1–S3）沒讀；樹距離公式只依正文 Methods。
- Canopy2 Algorithm 3 在 PMC 是圖，ARE 定義以程式為準。
- LongPhase-S／TO 只讀 WebFetch 轉述，標〔摘要〕。
- OncoPhase、Demeulemeester 2022、TreeHarmonizer 的模擬設計沒查。
