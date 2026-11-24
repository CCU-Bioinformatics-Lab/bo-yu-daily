# Bulk 建樹軟體：從定序資料到 clone tree

查核日：2026-11-07。用途：腫瘤演化學習網站的知識來源（繁體中文、白話）。本檔不提議新實驗，也不改模擬器。

標記：〔論文〕附 DOI 或 repo 內 `summary.md` 路徑；〔程式〕附 `檔案:行號`；〔推論〕是本檔的分析，沒有驗證。PubMed 摘要與 PMC 全文由 PubMed MCP 取得（2026-11-07）。

## 0. 結論

- 所有 bulk 建樹軟體都走同一條路：VAF → 用 purity 與 CN 換成 CCF → 把 CCF 相近的突變分成 clone → 在規則下排樹。差別在「哪一步用機率處理，哪一步先固定」。〔論文〕Tarabichi 2021 [10.1038/s41592-020-01013-2](https://doi.org/10.1038/s41592-020-01013-2)
- 每一步都靠一個假設：CN 大多是 clonal、ISA、同一群突變共用一個 CCF、sum rule。假設破了，錯誤會往下游傳。〔論文〕同上
- 只有一塊 bulk 樣本時，sum rule 可以證明「一定是直線」，但幾乎無法證明「一定是分枝」。crossing rule 需要兩塊以上樣本。〔論文〕同上
- 網站已有的規則章（`research/literature/surveys/tumor_evolution_history_2026-11-05/site/ch_c.py:265` 的 `rules()`，圖 rules-1 到 rules-6）講了 ISA、Dollo、perfect phylogeny、sum rule、crossing rule、clustering。本檔不重講規則本身，只寫「每個軟體在哪一步、用什麼方式套用這些規則」。〔程式〕

## 1. 流程圖與每一步的假設

```text
 BAM（tumor + normal）
   │ ① variant calling
   ▼
 somatic SNV 清單 + 每個 SNV 的 ref/alt read 數
   │ ② VAF = alt / (ref + alt)
   ▼
 VAF（每個 SNV 一個數，每個 sample 一個）
   │ ③ 用 SNP 的 logR、BAF 估 purity、ploidy、allele-specific CN
   ▼
 purity ρ、每個 segment 的 major/minor CN
   │ ④ VAF → CCF（要先決定 multiplicity m）
   ▼
 CCF（帶突變的腫瘤細胞比例）
   │ ⑤ 分群：CCF 相近 = 同一個 clone
   ▼
 clusters（每群一個 CCF）
   │ ⑥ 在 ISA / sum rule / crossing rule / Dollo 下搜樹
   ▼
 一棵或多棵相容的樹（含分數或 posterior）
   │ ⑦ 選樹、報告不確定性
   ▼
 clone tree（MAP、consensus、或候選樹清單）
```

有些軟體把 ④–⑥ 合在一個機率模型裡（PhyloWGS、PhyClone），有些一步一步固定（CONIPHER、LICHeE、CITUP、ClonEvol）。見 §2。

### ① Variant calling

| 項目 | 內容 |
|---|---|
| 輸入 | tumor 與 matched normal 的 BAM |
| 輸出 | somatic SNV 與 read 數 |
| 假設 | 呼叫到的 SNV 是真的 somatic；漏掉的 SNV 不會系統性偏向某些 CCF |
| 什麼會破 | germline SNP 誤判成 somatic，VAF 約 0.5，會形成 CCF > 1 的假 cluster。漏掉低 VAF 的 SNV，會讓低頻 subclone 的 CP 被高估。〔論文〕Tarabichi 2021 |
| 量化 | SMC-Het：幾乎所有方法都高估 subclonal SNV 的 CP；CP 越低、NRPCC 越低越嚴重。〔論文〕`research/literature/papers/M07_smchet_benchmark_2024/summary.md`（[10.1038/s41587-024-02250-y](https://doi.org/10.1038/s41587-024-02250-y)） |

### ② VAF

| 項目 | 內容 |
|---|---|
| 輸入 | alt、ref read 數 |
| 輸出 | VAF；多數軟體直接吃 read 數，不吃 VAF |
| 假設 | read 抽樣近似 binomial（或 beta-binomial） |
| 什麼會破 | 用固定變異數的 Gaussian 雜訊模型時，分群數會估錯。〔論文〕Tarabichi 2021。SMC-Het 的 sc2A 中，Gaussian 模型明顯比 binomial／beta-binomial 差。〔論文〕M07 `summary.md` |
| 軟體差異 | 吃 read 數：PhyClone、PyClone-VI、Pairtree、PhyloWGS、CALDER。吃已算好的頻率：LICHeE（VAF 或 CP）、CITUP（2×VAF）、ClonEvol（VAF 或 CCF）。〔程式〕見 §2 表 |

### ③ Purity 與 CN

| 項目 | 內容 |
|---|---|
| 輸入 | SNP 的 logR 與 BAF |
| 輸出 | purity、ploidy、每個 segment 的 major/minor CN |
| 假設 | 大部分 CNA 是 clonal，所以 logR 與 BAF 由整數 CN 產生。〔論文〕Tarabichi 2021 |
| 什麼會破 | (a) 一定可以用「更高 CN、更低 CP」同樣好地解釋同一段資料，所以 subclonal CN 本質上有歧義。(b) WGD：每個 CN 加倍、purity 降低，也是等價解。(c) 漏掉 breakpoint，會把不同 CN 的區段當成一段。〔論文〕Tarabichi 2021 |
| 量化 | SMC-Het 中 Battenberg：68 個 subclonal loss 漏 7 個，48 個 subclonal gain 漏 25 個。〔論文〕M07 `summary.md` |
| 建樹軟體怎麼用 | 本檔列的建樹軟體都**不自己估** purity 與 CN，全部當外部輸入。PhyClone／PyClone-VI 吃 `tumour_content` 與 major/minor CN〔程式〕haploclone `rust/src/data/pyclone.rs:214-230`；PhyloWGS 吃外部 CNV caller 結果與 cellularity〔程式〕phylowgs `parser/README.md:143`；Pairtree 吃使用者算好的 `var_read_prob`〔程式〕pairtree `README.md:180-193` |

### ④ VAF → CCF（multiplicity）

| 項目 | 內容 |
|---|---|
| 輸入 | VAF、purity ρ、total CN、major/minor CN |
| 輸出 | CCF；或在模型裡保留多個 multiplicity 候選 |
| 公式 | 期望 VAF = ρ·m·CCF / (ρ·CN_tumor + 2(1−ρ))。m 是帶突變的 copy 數。〔程式〕CONIPHER `R/clustering_helper_functions.R:666-670`（`f.function`）與 `:673-677`（`get.mut.mult`） |
| 假設 | 每個 SNV 所在區段只有一種 CN 狀態（clonal CN）；m 的範圍由 allele-specific CN 決定 |
| 什麼會破 | 只有 total CN 不夠：copy-neutral LOH 的 total CN 是 2，但 m 可以是 1 或 2；平衡的二倍體區段 m 只能是 1。subclonal 的 m 變化等於 subclonal CN 變化，會產生假 cluster。〔論文〕Tarabichi 2021 |
| 軟體差異 | **邊際化**：PhyClone／PyClone-VI 把 m = 1..major（突變在 CN 變化前）加一個「CN 變化後、m=1」的 genotype 等權平均，不輸出 m。〔程式〕haploclone `rust/src/data/pyclone.rs:135-160`；pyclone-vi `pyclone_vi/data.py:159-172`。**沿樹推**：PhyloWGS 依 SSM 與 CNV 在樹上的先後決定 VAF 修正。〔論文〕[10.1186/s13059-015-0602-8](https://doi.org/10.1186/s13059-015-0602-8)；`research/hcc1395_golden_tree_research/hcc1395_tumor_evolution_tree_review/08_phylowgs_model_review.md` §1。**使用者給定**：Pairtree 的 ω（例：二倍體 0.5、先擴增 ref 再突變 0.333）。〔程式〕pairtree `README.md:180-193`。**假設二倍體**：CITUP 頻率 = 2×VAF〔程式〕citup `README.txt:79`；ClonEvol 若給 CCF，就用 CCF/2 當 VAF〔程式〕clonevol `R/clonevol.r:2200-2205`；CALDER 假設突變在 copy-neutral 區段〔程式〕calder `README.md:44` |

### ⑤ 分群（clone = 一群 CCF 相同的突變）

| 項目 | 內容 |
|---|---|
| 輸入 | 每個 SNV 的 CCF（或 read 數加 CN） |
| 輸出 | cluster 與每群的 CCF |
| 假設 | (a) 可偵測的 SNV 大多屬於少數幾個 lineage。(b) ISA：每個位置只突變一次，不回復。(c) Dirichlet process 的 concentration 等超參數會影響群數。〔論文〕Tarabichi 2021 |
| 什麼會破 | 兩個 clone 的 CCF 接近時，會被合成一群；只有更多樣本能分開。最低頻的一群可能是很多中性生長的小 lineage 混在一起。〔論文〕Tarabichi 2021。MOBSTER 作者指出分群模型會把中性尾巴誤認成 subclone。〔論文〕[10.1038/s41588-020-0675-5](https://doi.org/10.1038/s41588-020-0675-5)（經網站 rules-6 引用） |
| 先分群或聯合 | 先分群：CONIPHER（內部跑 PyClone v0.13.1）〔程式〕CONIPHER `README.md:16`；Pairtree（`clustervars`，DPMM）〔程式〕pairtree `README.md:284-300`；LICHeE（同一 presence 型態的 SNV 一起分）〔程式〕lichee `README.md:7`；CITUP（`clustering.py`）〔程式〕citup `README.txt:93-97`；ClonEvol（吃外部 cluster）。聯合：PhyloWGS（TSSB）〔論文〕08 review §1；PhyClone（FS-CRP，可另給預分群，給了就不能再拆）〔論文〕`research/phyclone_research/summary.md` |

### ⑥ 在規則下搜樹

| 項目 | 內容 |
|---|---|
| 輸入 | cluster 與 CCF |
| 輸出 | 所有相容的樹，或樹的 posterior |
| 假設 | ISA 加「不消失」= perfect phylogeny；由此推出 sum rule（祖先 CCF ≥ 子代 CCF 總和）。多樣本時還有 crossing rule。〔論文〕Tarabichi 2021；網站 rules-3、rules-4、rules-5 |
| 什麼會破 | 突變跟著 DNA 一起消失（Dollo 型 loss），會產生看似違反 ISA 的突變，在單樣本與多樣本都會造成錯誤。〔論文〕Tarabichi 2021。R01 的 HGSOC 資料用 infinite sites with loss 模型。〔論文〕`research/literature/papers/R01_mcpherson_hgsoc_2016/summary.md` |
| 規則怎麼套 | **硬約束**：PhyClone 的 DP 讓節點 CCF 至少等於子代 CCF 的卷積總和〔程式〕haploclone `rust/src/tree.rs:4-10`；PhyloWGS 用 node mass 參數化，φ_v = η_v + Σ 子代 φ〔論文〕08 review §1；Pairtree 用 η ≥ 0 的 projection〔程式〕pairtree `lib/phi_fitter_projection.py:25-58`。**有容忍度的檢查**：LICHeE 子代 VAF 總和不能超過父代 + 誤差邊界〔程式〕lichee `LICHeE/src/lineage/PHYTree.java:156-173`；CONIPHER 每一層的 CCF 下界總和不能超過 trunk 上界 + 10〔程式〕CONIPHER `R/treebuilding_helper_functions.R:233,1781-1806`；ClonEvol 用 bootstrap 檢定「父 − 子總和 ≥ 0」〔程式〕clonevol `R/stat.r:140-160` |

### ⑦ 選樹與報告

| 項目 | 內容 |
|---|---|
| 輸入 | 相容樹集合或 MCMC trace |
| 輸出 | 一棵代表樹，加上替代樹或 posterior 摘要 |
| 假設 | 分數最高的樹最接近真相 |
| 什麼會破 | 相容樹很多時，選一棵常是任意的，或依賴驗證不足的假設；所以應報告不確定性。〔論文〕Tarabichi 2021 |
| 軟體差異 | PhyClone：MAP、consensus、topology report〔程式〕haploclone `rust/src/post.rs:386,451,475`。CONIPHER：最低 sum condition error 的樹，加所有替代樹與 edge probability〔程式〕CONIPHER `R/main_treebuilding_functions.R:156-167`、`README.md:103-106`。LICHeE：依 error score 排序的樹〔程式〕lichee `PHYTree.java:205-230`。Pairtree：tree posterior〔程式〕pairtree `lib/tree_sampler.py:678` |

## 2. 工具比較表

說明：「單／多」指 sample 數。「CCF 怎麼算」對應 §1 ④。「規則」只列程式或論文明寫的。

| 工具 | 輸入 | CCF 怎麼算 | 分群 | 套用的規則 | 搜樹方法 | 輸出 | 單一 bulk 樣本的已知限制 |
|---|---|---|---|---|---|---|---|
| **PhyClone**（2025） | read 數 + clonal major/minor CN + purity；單或多；SNV only〔論文〕M01 `summary.md` | emission 裡三群細胞 [1−t, t(1−f), t·f]〔程式〕haploclone `rust/src/data/pyclone.rs:105`；m 等權邊際化〔程式〕`pyclone.rs:135-160` | 聯合（FS-CRP）；可接受固定預分群〔程式〕`pyclone.rs:296-300` | ISA、sum rule（DP 卷積）〔程式〕`tree.rs:4-10`；mutation loss 只用 outlier 吸收，outlier prior 依染色體分布檢定指派〔程式〕`rust/src/data/loss.rs:1-3,54` | Particle Gibbs + SMC，加 subtree PG、SPR、data-point Gibbs、α 重抽〔程式〕`rust/src/run.rs:185-195,237,256-259` | MAP、consensus、trace〔程式〕`post.rs:386,475` | 論文自述：clone 數不應遠超過 sample 數；single-sample 證據最薄〔論文〕M01 `summary.md`「可支持的範圍」 |
| **PyClone**（2014） | read 數 + CN + purity〔論文〕[10.1038/nmeth.2883](https://doi.org/10.1038/nmeth.2883) | 依 CN 給 genotype prior 後邊際化〔論文〕同上摘要 | 只分群（摘要稱 Bayesian clustering）〔論文〕PyClone 摘要 | 每段只假設一次 CN 變化；**不建樹**〔論文〕Tarabichi 2021 | 不搜樹；分群的取樣方法本檔沒讀全文，不主張 | cluster 與 CP | 不給樹 |
| **PyClone-VI**（2020） | 同 PhyClone 的 TSV〔程式〕pyclone-vi `README.md:99-107` | 和 PhyClone 同一個 `get_major_cn_prior`〔程式〕`pyclone_vi/data.py:159-172` | 只分群；有上限的 mixture，Dirichlet 權重先驗〔程式〕`cli.py:47,107`；`inference.py:71-75` | 不建樹 | variational inference + random restarts〔程式〕`cli.py:72` | cluster、指派機率〔程式〕`README.md:130-138` | 不給樹；常被當 PhyClone、CONIPHER 等的前分群 |
| **Pairtree**（2022） | read 數 + ω（var_read_prob）；1 到 100 samples；SNV〔論文〕[10.1158/2643-3230.BCD-21-0092](https://doi.org/10.1158/2643-3230.BCD-21-0092)；〔程式〕`README.md:180-193` | P = ω·φ，binomial〔程式〕`lib/tree_sampler.py:25-39`；root = normal，φ[0]=1，所以 purity 沒有獨立參數〔程式〕`tree_sampler.py:30`、`README.md:437` 〔推論〕 | 先分群（DPMM，`linfreq` 或 `pairwise`）〔程式〕`README.md:284-300` | ISA〔程式〕`README.md:499`；pairwise 五類關係：garbage、cocluster、A→B、B→A、不同分枝〔程式〕`lib/common.py:30-36`；sum rule 由 η ≥ 0 的 projection〔程式〕`lib/phi_fitter_projection.py:25-58` | MCMC，proposal 由 pairs tensor 引導〔程式〕`tree_sampler.py:362-380,449` | tree posterior、φ、η〔程式〕`README.md:437-445` | 不建模 CN 與 loss；違反 ISA 的突變要當 garbage 移除〔程式〕`README.md:216-229,499` |
| **CONIPHER**（2024） | read 數 + CN + purity，multi-region；SNV＋CN〔論文〕[10.1038/s41596-023-00913-9](https://doi.org/10.1038/s41596-023-00913-9)（DOI 由 repo methods survey 記錄；PubMed 以 CONIPHER 關鍵字沒找到） | PhyloCCF：binomial 格點，期望 VAF 用 purity 與 local CN〔程式〕CONIPHER `R/clustering_helper_functions.R:709-730` | 先分群（PyClone v0.13.1）〔程式〕`README.md:16`；移除只落在少數染色體的 cluster〔程式〕`R/treebuilding_helper_functions.R:1426-1440` | crossing rule：每個 region 做 Wilcoxon，任何 region 顯著較大就不能當後代〔程式〕`treebuilding_helper_functions.R:2531-2580`；sum rule：每層下界總和 ≤ trunk 上界 + 10〔程式〕`:233,1781-1806`；在 tree building 程式以 loss／dollo 關鍵字沒找到 loss 模型 | 組合式：建 nesting 圖，剪枝，移除造成衝突的 cluster，再長替代樹〔程式〕`:160,830` | 預設樹 + 所有替代樹 + 排名〔程式〕`R/main_treebuilding_functions.R:156-167` | 設計給多 region；單 region 時 Wilcoxon 只剩一組比較，crossing rule 失效〔推論〕；程式註解自留「one region case」待查〔程式〕`treebuilding_helper_functions.R:536` |
| **PhyloWGS**（2015） | read 數 + 外部 CNV（含 cellularity）；單或多；SSM＋CNV〔論文〕[10.1186/s13059-015-0602-8](https://doi.org/10.1186/s13059-015-0602-8) | 依 SSM 與 CNV 在樹上的先後修正 VAF；無 phase 時平均兩種放法〔論文〕08 review §1 | 聯合（TSSB） | sum rule（mass 參數化）〔論文〕08 review §1 | MCMC：slice sampling 指派 + MH node mass〔程式〕phylowgs `evolve.py:171-210`、`tssb.py:82` | tree 樣本與 likelihood | 慢；PhyClone 論文中 PhyloWGS 慢一個數量級以上〔論文〕M01 `summary.md`；topology 只能靠逐一 datum 重指派間接改變〔論文〕08 review §3 |
| **CITUP**（2015） | 頻率 = 2×VAF；多 sample〔程式〕citup `README.txt:79`；〔論文〕[10.1093/bioinformatics/btv003](https://doi.org/10.1093/bioinformatics/btv003) | 假設二倍體雜合 | 先分群〔程式〕`README.txt:93-97`；iterative 版可邊搜邊指派〔程式〕`README.txt:121-129` | 系統發生約束（摘要用詞）；細節本檔沒讀全文 | 列舉所有 ≤ N 節點的拓樸，對每棵用 CPLEX 求最佳頻率〔程式〕`README.txt:85,101-105` | 最佳樹 + 各樹目標值與 BIC〔程式〕`README.txt:129` | 不處理 CN；全文未取得（PubMed 無 PMCID），單樣本表現本檔沒查 |
| **LICHeE**（2015） | VAF 或 CP；多 sample；SNV〔程式〕lichee `README.md:5,25`；〔論文〕[10.1186/s13059-015-0647-8](https://doi.org/10.1186/s13059-015-0647-8) | 不做 CN 校正；可直接吃 CP〔程式〕`README.md:25` | 先分群：同一 presence/absence 型態的 SNV 一起分〔程式〕`README.md:7` | crossing rule：每個 sample 父 ≥ 子 − 誤差，才加邊〔程式〕`PHYNetwork.java:185-230`；sum rule 加誤差邊界〔程式〕`PHYTree.java:156-173`；presence 型態隱含 ISA〔推論〕 | 在約束網路上列舉 spanning tree（Gabow–Myers）〔程式〕`PHYNetwork.java:425-450` | 依 error score 排序的樹〔程式〕`PHYTree.java:205-230` | 單樣本時所有 SNV 的 presence 型態都一樣，失去分組依據〔推論〕 |
| **ClonEvol**（2017） | cluster 後的 VAF 或 CCF；單或多〔論文〕[10.1093/annonc/mdx517](https://doi.org/10.1093/annonc/mdx517) | 給 CCF 時用 CCF/2 當 VAF，即假設二倍體雜合〔程式〕clonevol `R/clonevol.r:2200-2205` | 吃外部 cluster | sum rule 用 bootstrap 檢定〔程式〕`R/stat.r:140-160`；多樣本時合併各樣本的樹〔程式〕`R/clonevol.r:1531` | 列舉所有符合 sum rule 的樹〔程式〕`R/clonevol.r:172` | 所有相容樹 | B04 的 S14 病人：ClonEvol 同時給出分枝與直線模型，作者靠 long read 選直線〔論文〕`research/literature/papers/B04_lung_longread_phasing_2022/summary.md` |
| **SCHISM**（2015） | 突變 cellularity（CCF）；multi-region〔論文〕[10.1371/journal.pcbi.1004416](https://doi.org/10.1371/journal.pcbi.1004416) | 使用者給，或用 purity 估；1.1.3 版加入非整倍體區段估計〔程式〕SCHISM `README.md:23`、`SCHISM/CE.py:84-90` | 1.1.0 版加入分群模組〔程式〕`README.md:20` | lineage precedence（= sum／順序）與 lineage divergence 規則，用假設檢定〔程式〕`README.md:5-9` | genetic algorithm〔程式〕`README.md:9` | 排序的候選樹 | 論文：至少 3 個 tumor sample 時 power ≥ 0.8〔論文〕SCHISM 摘要 |
| **CALDER**（2019） | 縱向多時間點 read 數；SNV〔程式〕calder `README.md:35` | 假設 copy-neutral，read 數比例 = 細胞比例〔程式〕`README.md:44` | 建議外部 Absence-Aware Clustering〔程式〕`README.md:42` | sum rule 加時間順序約束〔論文〕[10.1016/j.cels.2019.05.010](https://doi.org/10.1016/j.cels.2019.05.010) | MILP〔論文〕methods survey `fulltext.md:83` | 樹、頻率矩陣〔程式〕`README.md:50` | 需要多時間點；單樣本不適用 |
| **MEDICC2**（2022） | 每個 sample 的 haplotype-specific CN（`cn_a`, `cn_b`）；**沒有** SNV 與 read 數〔程式〕medicc2 `README.md:46,76` | 不算 CCF；樣本是樹的葉子 | 不分群 | 最少事件距離：區段 gain/loss、LOH、WGD；CN=0 不能再 gain〔論文〕`research/literature/papers/B05_medicc2_2022/summary.md` | pairwise 距離 + neighbor joining〔論文〕同上；bootstrap〔程式〕`README.md:53-54` | 樣本樹與祖先 CN〔程式〕`README.md:92-93` | 至少需要 2 個非二倍體 sample 才能建樹〔程式〕`README.md:79`；一塊 bulk 無法用 |

外部程式的版本：CONIPHER `192a29c`、pyclone-vi `0730683`、LICHeE `26c2a70`、ClonEvol `7aff737`、CALDER `41d6c83`、PhyloWGS `2205be1`、CITUP `deadbdf`、SCHISM `46ad10c`（各為 GitHub 預設分支，2026-11-07 淺 clone 到 scratchpad，未放進 repo）；MEDICC2 只讀 `ICCB-Cologne/medicc2` 的 README（master）。Pairtree 讀 repo submodule `research/simulation_pipeline_research/upstream/pairtree/`（`13e33dd`）。haploclone 讀 `/bip8_disk/boyu114/haploclone/`（branch `rust-port`，`bdb1891`）。

### 三個最重要的差異

1. **CN 與 multiplicity 在哪裡處理。** 一端是模型內處理（PhyloWGS 依樹上先後；PhyClone／PyClone-VI 在 genotype 上邊際化），中間是使用者給（Pairtree 的 ω、CONIPHER 的 PhyloCCF），另一端是直接假設二倍體（CITUP、ClonEvol、CALDER、LICHeE）。〔程式〕見表。MEDICC2 反過來只用 CN。〔論文〕B05
2. **先分群還是聯合推。** 先分群的軟體，分群錯了樹就無法修正（CONIPHER、Pairtree、LICHeE、CITUP、ClonEvol）。PhyClone 可以聯合推，但給了預分群就不能再拆。〔論文〕`research/phyclone_research/summary.md`。PhyClone 論文中所有方法共用 PyClone-VI 前分群，所以 V-measure 差異主要反映合併能力。〔論文〕M01 `summary.md`
3. **規則是硬約束、統計檢定，還是有容忍度。** PhyClone、PhyloWGS、Pairtree 讓 sum rule 在參數化上永遠成立；CONIPHER、ClonEvol、SCHISM 用檢定決定關係；LICHeE、CONIPHER 加固定誤差邊界。〔程式〕見表。對 mutation loss，只有 PhyClone（outlier）與 R01 的 loss 模型有明確處理；其他工具在本檔讀到的程式內沒有 loss 模型。〔程式〕〔論文〕

## 3. 只有一塊 bulk 樣本：能識別什麼、不能識別什麼

### 可以識別

- **哪些突變是 clonal，有沒有 subclone。** 單樣本中 subclonal 的突變，在整個腫瘤也一定是 subclonal，所以單樣本可以給 heterogeneity 的下界。〔論文〕Tarabichi 2021
- **一定是直線的關係。** CP(A) > CP(B) 且 CP(A) + CP(B) > 祖先 CP 時，A 一定是 B 的祖先（sum rule，鴿籠原理）。〔論文〕Tarabichi 2021；網站 rules-4
- **clonal 節點與它的直接子節點。** SMC-Het 31 個方法中，只有 clonal 變異和它的直接後代可靠。〔論文〕M07 `summary.md`
- **少數分枝。** (a) 某 SNV cluster 的 CP 和某個 CNA 既不能是祖先也不能是後代時。(b) 同一條 read 上兩個 SNV 互斥時（read phasing）。〔論文〕Tarabichi 2021。B04 用 long read 在 S14 排除了分枝模型，但只約束局部關係。〔論文〕B04 `summary.md`

### 不能識別（或很弱）

- **分枝與直線。** 任何一組單樣本 CP 常常都和直線樹相容，所以很難確定分枝。〔論文〕Tarabichi 2021；網站 rules-1、rules-5
- **crossing rule 完全用不上。** 它需要兩塊以上樣本的大小順序反轉。〔論文〕Tarabichi 2021。CONIPHER 的 nesting 檢定、LICHeE 的 presence 型態，都依賴多個 sample。〔推論〕依 §2 的程式行為
- **CCF 相近的 clone。** 會被合成一群；要更多樣本才能分開。單樣本也會低估 subclone 數，subclone 可能看起來是 clonal（illusion of clonality）。〔論文〕Tarabichi 2021
- **深層結構。** 不同腫瘤和方法之間差異很大；推錯 parent 時多半錯到相近的 node。〔論文〕M07 `summary.md`
- **CN 主導的樹。** MEDICC2 至少要 2 個非二倍體 sample。〔程式〕medicc2 `README.md:79`
- **作者的建議。** 「tree inference should generally be restricted to multi-sample studies」。〔論文〕Tarabichi 2021

### 單樣本時決定能看到多少的因素

- **NRPCC**（每條染色體 copy 的 read 數）= ρ·d / (ρ·ψ + 2(1−ρ))。SMC-Het 建議單樣本 NRPCC ≥ 32；NRPCC 低時 purity 被高估。〔論文〕M07 `summary.md`。Tarabichi 2021 指出 NRPCC > 10 的樣本多數至少有一個 subclone；NRPCC 10 約等於二倍體、50% purity 的 40×。〔論文〕Tarabichi 2021
- **方法選擇大於腫瘤特徵**：algorithm 解釋 19–35% 的分數變異。〔論文〕M07 `summary.md`
- **PhyClone 本身**：論文的優勢集中在多樣本模擬；single-sample 是證據最薄的區域。〔論文〕M01 `summary.md`

## 4. 空缺與限制

- **CONIPHER 論文**：PubMed 以 `CONIPHER`、`Grigoriadis Swanton ... TRACERx protocol` 兩組關鍵字沒找到；DOI 取自 repo 的 methods survey。CONIPHER 的行為只來自程式。
- **CITUP**：PubMed 只有摘要，沒有 PMCID；約束的細節只來自 README。
- **PyClone 原版**：只讀摘要與 Tarabichi 2021 的描述，沒讀全文；MCMC 細節本檔不主張。
- **全文沒讀**：Pairtree、LICHeE、ClonEvol、CALDER、SCHISM 的全文都沒讀；表中描述只來自摘要與程式。〔論文〕〔程式〕
- **單樣本 benchmark**：在 M07（SMC-Het）之外，本檔讀過的來源內，沒找到用單一 bulk 樣本比較 PhyClone、Pairtree、CONIPHER 樹準確度的研究。SMC-Het 沒有測 PhyClone。〔論文〕M07 `summary.md`
- **long read**：在 CONIPHER、pyclone-vi、LICHeE、ClonEvol、CALDER、PhyloWGS、CITUP、SCHISM 的程式與 README（`.py/.R/.r/.java/.md/.txt`）及 Pairtree 的 `lib/`、README 內，以 `co-occurr`、`same read`、`phas` 關鍵字沒找到同一 read 共現的輸入（命中的兩處是 PhyloWGS 的 read 擷取註解與 Pairtree 的「two phases」）。〔程式〕PhyloWGS 只用 maternal/paternal CN 區分擴增放在哪條 allele，無 phase 時平均。〔論文〕08 review §1。PhyClone 原版完全沒有 haplotype。〔論文〕M01 `summary.md`。同 read 共現在 2026-11-04 已決定先不列為需求（`CLAUDE.md`）。
- **mutation loss**：Tarabichi 2021 說它「relatively frequent」；但本檔沒有找到針對單一 bulk 樣本量化 loss 影響的研究。
