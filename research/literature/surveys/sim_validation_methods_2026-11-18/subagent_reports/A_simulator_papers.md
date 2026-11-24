# 已發表的腫瘤／定序模擬器怎麼驗證「接近真實」

調查日期：2026-11-18。範圍：使用者指定的模擬器，加上搜尋時找到、和三個重點問題相關的論文。
來源取得方式：Europe PMC 全文 XML（PMC 網站本身擋 reCAPTCHA）、bioRxiv、arXiv PDF、GitHub、本機 submodule `research/simulation_pipeline_research/upstream/`。
標記：〔論文〕附 URL＋章節；〔程式〕附 repo 檔案；〔推論〕是本文整理者的判斷，不是作者結論。

---

## 0. 結論先講

1. **多數模擬器沒有把輸出和真實資料做量化比較。** 它們的「真實」主要來自輸入：從真實病人抽參數（CONIPHER、SCOUT／ProCESS、PCAWG 的 PhylogicSim500）、用真實 read 當底（BAMSurgeon、tHapMix、ClairS）、或從資料庫抽突變特徵（MOV&RSim、SCOUT）。Lai et al. 2024 回顧 51 個模擬方法，建議清單裡沒有「和真實資料比對輸出」這一項。〔論文〕https://arxiv.org/pdf/2402.09599 Recommendations
2. **有做輸出比對的，多半只比 read 層統計，而且是看圖。** 例：HeteroGenesis 的 w-Wessim 比 on-target 比例與 coverage mode；MosaicSim 比 GC、read 長度、quality；ClairS-TO 把合成與真實 cell line 的 VAF 分布並排畫。沒有一個用距離或檢定定義「差多少算一樣」。
3. **「同一組參數餵兩個模擬器」的例子只找到一個：** stochasticSim vs BAMSurgeon（NAR Cancer 2023, zcad051）。但它比的是兩者和**真值**的差，不是和真實資料的差。
4. **最嚴謹的「模擬 vs 真實」做法在演化動力學文獻：** ABC 擬合加後驗預測圖（Williams 2018）、ABC-SMC 用 Wasserstein／Euclidean 距離（Chkhaidze 2019，只在合成資料上驗證）、把真實多區域資料投影到模擬的指標空間（Sun 2017、Noble 2022）。這些比的是 VAF 分布或區域間分歧度，仍是摘要統計，不是直接比樹。
5. **樹層級的真實性驗證幾乎沒有。** 找到最接近的是 SMC-Het：同一批重建方法在模擬腫瘤和一顆真實高深度腫瘤（PD4120，參考是 consensus 重建）上的行為趨勢是否一致。Pairtree 在 14 位 B-ALL 病人上和專家樹比 VAF 擬合度。兩者都是「方法在真實資料上的表現」，不是「模擬樹像真實樹」。
6. **long read 腫瘤模擬器：** 在 Europe PMC、bioRxiv、Google 類搜尋（關鍵字 long-read／nanopore／PacBio＋tumor simulator＋subclonal）內，沒找到「有 clone tree 真值＋long read」且做過真實比對的工具。最接近的是 ClairS／ClairS-TO 的「混合兩個 GIAB 真實 long read 樣本」做合成腫瘤，以及 MosaicSim 可設 read 長度到 2000 bp。
7. **文件名勘誤：** NAR Cancer 2023 zcad051「Comprehensive and realistic simulation of tumour genomic sequencing data」不是回顧，是 O'Sullivan & Seoighe 的 stochasticSim 工具論文。〔論文〕https://doi.org/10.1093/narcan/zcad051 Abstract

---

## 1. 逐一模擬器

每項依 CLAUDE.md L7 先寫：真值來源／讀長／輸入／生成程式是否公開。然後寫：跟真實資料比了什麼、怎麼比、能證明什麼、不能證明什麼。

### 1.1 CONIPHER 模擬（TRACERx_simulation_tool，Grigoriadis et al. 2024 Nat Protoc）

- 真值：模擬（clone tree、每個 SNV 的 clone、CN）。讀長：無 read，只輸出計數。輸入：參數；預設從病人摘要表抽。程式公開：是，`zaccaria-lab/TRACERx_simulation_tool`（BSD-3）。〔程式〕README.md
- **跟真實比了什麼：沒有比輸出。** 真實性只來自「參數從 TRACERx 病人摘要表抽」：coverage、purity、SNV 數、truncal 比例、gain／loss 比例、WGD。〔程式〕`src/make_simulation.py:11`（讀 `../data/TRACERx_data.tsv`）、`:32`（sample_parameters）、`:90`（purity 只取 >0.2 的病人值）
- README 自己寫，附的資料是「randomly simulated dataset of patient summary genomic information」，真實 TRACERx 表要等公開後替換。〔程式〕README.md「Data」段
- `eval/eval_functions.ipynb` 只比重建和真值（ARI、ancestry accuracy、truncal、noise 分類），不比真實資料。〔程式〕eval/eval_functions.ipynb
- 能證明：參數範圍落在 TRACERx 觀察過的範圍內。不能證明：參數之間的相關性被保留（只有 gain／loss 成對抽，其餘各自獨立抽，見本機 `research/simulation_pipeline_research/notes/05_OTHER_SIMULATORS.md` §摘要表的用途〔程式〕）；也不能證明輸出的 VAF 分布或樹形像真實。
- Nature Protocols 全文本次沒讀到（只看到出版資訊頁 https://www.nature.com/articles/s41596-023-00913-9）；protocol 裡有沒有真實比對，在本次來源內沒查證。

### 1.2 Pairtree 模擬（pearsim；Wintersinger et al. 2022 Blood Cancer Discov）

- 真值：模擬 clone tree。讀長：無 read，只有 var／total 計數。輸入：參數網格（subclone 3／10／30／100、sample 1–100）。程式公開：是，`morrislab/pearsim`（無授權檔）。〔論文〕https://doi.org/10.1158/2643-3230.bcd-21-0092 Methods「Selecting Comparison Methods and Generating Simulated Data」
- 跟真實比了什麼：**模擬資料本身沒有和真實比。** 作者只說「designed the simulation process to generate realistic, diverse, and resolvable clone trees」，細節在補充資料。subclone 數的選擇有引用依據（50x WGS 約可分 3 群；B-ALL 高深度多樣本約 30 群）。〔論文〕同上
- 真實資料另一條路：14 位 B-ALL 病人（診斷＋復發＋PDX，13–90 個樣本，中位深度 212），以專家建的樹算 MAP subclonal frequency 當 baseline，比各方法的 VAF loss（bits）。〔論文〕同上 Results「Pairtree Met or Exceeded Expert Baselines on Real Data」、Methods「Benchmarking…」
- 能證明：方法在真實資料上的擬合不比專家樹差。不能證明：專家樹是真值；也不能證明模擬器的樹分布像真實樹。

### 1.3 MASCoTE（raphael-group，HATCHet 論文附帶）

- 真值：模擬 clone 基因體與 phylogeny，有 CNA 與 WGD；germline SNP。頁面沒提 somatic SNV。讀長：頁面未寫。輸入：clone 比例 u 等。程式公開：是，https://github.com/raphael-group/mascote 〔論文／網頁〕https://raphael-group.github.io/projects/mascote
- 跟真實比了什麼：在專案頁沒找到真實比對的描述。本機筆記也記為「只有 CNA，沒有 somatic SNV」。〔程式〕本機 `notes/09_HOW_SIMULATORS_ARE_BUILT.md` §7
- HATCHet 論文（Zaccaria & Raphael 2020 Nat Commun）全文本次沒讀；裡面有沒有 MASCoTE 對真實的比較，在本次來源內沒查證。

### 1.4 stochasticSim（NAR Cancer 2023, zcad051；O'Sullivan & Seoighe）

- 真值：完整（每個非 reference 鹼基的來源都知道，含 germline、定序錯誤、比對錯誤）。讀長：短讀長（ART，exome）。輸入：1000 Genomes HG00110 的 phased 個人化基因體＋指定的 VAF 分布。程式公開：是，https://github.com/BrianOSullivanGit/stochasticSim 〔論文〕https://doi.org/10.1093/narcan/zcad051 Materials and Methods、Data Availability
- **同一組參數餵兩個模擬器：有。** 同樣 10,000 個 VAF=0.035 的點突變，分別用 stochasticSim 與 BAMSurgeon 放入，跑 Mutect2。總偵測數接近（BAMSurgeon 2130／3016／4376／5303；stochasticSim 2008／3349／4473／5398，對應 100×–600×），但 VAF 頻譜明顯不同（補充圖 S2）。〔論文〕同上 Results「Misestimation of mutation frequencies」
- 差異的機制：BAMSurgeon 用「VAF×深度」決定改幾條 read，VAF 10%、深度 30 時一定剛好 3 條 alt；真實資料 alt read 數是隨機變數。〔論文〕同上 Introduction
- 比的對象：**真值與理論分布，不是真實腫瘤資料。** 能證明：決定性 spike-in 會讓觀測 VAF 少了二項抽樣變異，兩個模擬器在同一下游流程會給出不同 VAF 頻譜。不能證明：哪一個更像真實腫瘤（沒有拿真實 VAF 頻譜比）。
- 和 diplosim 的關係〔推論〕：diplosim 本來就是 binomial 抽計數，不存在這個 spike-in 偏差；但「同參數、兩版本、同下游」的設計可直接借用。

### 1.5 BAMSurgeon（Ewing et al. 2015 Nat Methods，ICGC-TCGA DREAM SMC-DNA）

- 真值：spike-in 的 SNV／indel／SV 位置。讀長：用真實短讀長 BAM（HCC1143 等）改寫。輸入：真實 BAM＋BED。程式公開：是。〔論文〕https://doi.org/10.1038/nmeth.3407 補充 Fig.1 說明
- 跟真實比了什麼：(a) 偽陽性的三核苷酸 profile「very similar to one found in human tumors」；(b) 換 aligner（NovoAlign）與換 cell line（HCC1954）後，四個 caller 的排名不變。〔論文〕同上 Abstract、補充圖說明
- 怎麼比：看排名是否穩定、看 profile 圖，沒有距離或檢定。
- 能證明：benchmark 結論對 aligner、cell line 不敏感。不能證明：subclonal 結構或 VAF 分布像真實（zcad051 指出它是決定性 spike-in，見 1.4）。

### 1.6 SMC-Het（Salcedo et al. 2020 Nat Biotechnol；BAMSurgeon 擴充版）

- 真值：設計的 clone tree（五顆依已發表的 prostate、lung、CLL、breast、colon subclonal 結構）。讀長：短讀長，用 GIAB trio 的真實 read 依 phase 分成每條染色體兩個 BAM。程式公開：論文說 CPAN `NGS-Tools-BAMSurgeon`（本機筆記 09 §4.7）。〔論文〕https://doi.org/10.1038/s41587-019-0364-z「Simulating accurate subclonal tumor genomes」「Phasing of mutations」
- 作者選模擬的理由：沒有深度單細胞資料當金標準，也沒有能配任意樹形的單細胞資料。〔論文〕同上「Simulating accurate subclonal tumor genomes」
- **跟真實比了什麼：** 加一顆真實腫瘤 PD4120（188×），以 full-depth 的高品質 consensus 重建當金標準；模擬與真實腫瘤都 down-sample 成 8–128×，跑同樣的 caller＋重建方法。比較「深度對準確度的影響」「方法排名」在模擬與真實是否一致：兩者都看到深度加倍約提高 0.1 分；真實腫瘤上 DPClust 在 SC1 勝、PhyloWGS 在 SC2 勝，和模擬一致；但 MutationSeq 在真實腫瘤表現比模擬好很多。〔論文〕同上「General features of subclonal reconstruction」「Error profiles of subclonal reconstruction algorithms」
- 怎麼比：GLM 檢定因子效果，再看模擬與真實方向是否相同。
- 能證明：模擬資料能重現「方法行為趨勢」。不能證明：模擬樹或過程像真實；真實端的參考只是 consensus 重建，不是真值；真實端只有一顆腫瘤。

### 1.7 PCAWG 的 PhylogicSim500 與 SimClone1000（Dentro et al. 2021 Cell）

- 真值：模擬 subclonal 結構。PhylogicSim500：CN profile 從 PCAWG 樣本抽，其他參數從固定分布獨立抽；真值公開供調參。SimClone1000：965 個樣本，grid design「to cover the collection of scenarios encountered in the PCAWG samples」，真值在評估前保密。〔論文〕https://doi.org/10.1016/j.cell.2021.03.009 Results（methods 評估段）
- 程式公開：SimClone1000 是，https://github.com/galder-max/SimClone1000（README 沒提 PCAWG 校準或驗證）。〔程式〕README
- 跟真實比了什麼：本次讀到的全文段落中，沒看到把模擬輸出和 PCAWG 資料做統計比對。做法是「兩個獨立模擬器＋多個方法」，看方法表現是否跨模擬器一致。
- 能證明：結論不依賴單一模擬器。不能證明：任何一個模擬器像真實。

### 1.8 PSiTE（Yang et al. 2019 Bioinformatics）

- 真值：沿使用者給的 phylogeny 放 SNV、CNV，輸出 NHX 樹與真實頻率。讀長：短讀長（ART；WES 用 Wessim／CapGem）。輸入：phylogeny＋germline 基因體。程式公開：是，https://github.com/hchyang/PSiTE 〔論文〕https://doi.org/10.1093/bioinformatics/btz028 §2.1–2.3
- 跟真實比了什麼：主文沒有。結論稱「realistic tumor samples」，但沒寫比什麼；補充資料只提到計算效能。〔論文〕同上 Conclusions
- 註：使用者 2026-10 已把 PSiTE 排除在比較範圍外（本機筆記 09），這裡只當文獻對照。

### 1.9 HeteroGenesis＋w-Wessim（Tanner et al. 2019 Bioinformatics）

- 真值：使用者給的 clone 結構，產生每個 clone 的 FASTA。讀長：短讀長 exome。輸入：`structure` 參數。程式公開：是（GPL-3.0）。〔論文〕https://doi.org/10.1093/bioinformatics/bty1063 §2
- **新舊版本 vs 真實：有，而且是 read 層。** 舊工具 Wessim 和新 w-Wessim，用 capture kit probe 時 on/near-target 比例為 98.1%／99.6%，coverage mode 80×／66×；三個真實 WES（各 70M reads）的 coverage mode 是 8–29×，真實 on-target 約 65%。改用真實 WES read 當 probe 後，w-Wessim 得到 79.7% on/near target、mode 28×，「match the distribution of reads seen in the real data」。〔論文〕同上 §2.2.2、§3.2；補充圖 S5、S6
- 怎麼比：兩個摘要數字＋分布圖，沒有距離或檢定。
- 能證明：新版 read 分布比舊版接近真實 WES。不能證明：HeteroGenesis 的演化結構像真實；摘要裡說的「more complex and realistic」是功能清單比較（補充資料），不是資料比對。

### 1.10 VISOR（Bolognini et al. 2020 Bioinformatics）

- 真值：每條 haplotype 的 SV（使用者 BED）。讀長：短、long、linked read 都可。輸入：每條 haplotype 一個 BED。程式公開：是，https://github.com/davidebolo1993/VISOR 〔程式〕README
- 在 README 沒找到 clone tree 或真實比對的描述。論文全文本次沒讀到（OUP 連結失敗）。使用者已排除（沒有樹），只當對照。

### 1.11 tHapMix（Ivakhno et al. 2017 Bioinformatics）

- 真值：CNV BED（每條 haplotype 的 copy number）＋可選 somatic SNV VCF；clone 樹由使用者或隨機參數給。讀長：真實 Illumina read（Platinum Genomes NA12878／NA12882，200×，依 17 人家系 phase 分 haplotype）。程式公開：是（Illumina GitHub）。〔論文〕https://doi.org/10.1101/057414 Methods「Deriving phased BAM files」「Truth files for simulation」
- 跟真實比了什麼：只有「真值集和 karyotype 比對（如有）」以及人工檢查 coverage、allele ratio、mapping。沒有把模擬樣本和真實腫瘤做統計比較。〔論文〕同上
- 重點〔推論〕：「用真實 read 依 haplotype 分好再混」讓 read 層真實性來自真實資料本身，這和 ClairS 的混樣同一思路。

### 1.12 MosaicSim（Srivatsa et al. 2023 J Comput Biol；bioRxiv 2022「A Simulator for Somatic Evolution Study Design」）

- 真值：coalescent clone 演化＋每個 clone 的突變。讀長：可設 75–2000 bp（有「long-read high error-rate designs」）；支援 WGS、exome、單細胞、liquid biopsy。程式公開：是，https://github.com/CMUSchwartzLab/MosaicSim 〔論文〕https://doi.org/10.1101/2022.05.01.487551 §2.3–2.6、§3.4
- **跟真實比了什麼：** §3.5「Comparison to Real Cancer Reads」：一個大腸癌病人的 Ion Torrent panel（SRA SRX9731615）vs 模擬 150 bp exome read。比 GC（真實 46%、模擬 44%）、read 長度分布、base quality。〔論文〕同上 §3.5
- 怎麼比：看圖＋摘要數字，沒有距離或檢定。
- 能證明：read 層基本統計大致相近。不能證明：clone 結構或 VAF 分布像真實；平台不同（Ion Torrent vs 模擬 Illumina 型），比對本身很粗。

### 1.13 MOV&RSim（BMC Bioinformatics 2025）

- 真值：使用者給的 clone 樹（parent、child、突變數）＋變異。讀長：短讀長（改自 Synggen，從真實 BAM 學 read 特徵）。輸入：COSMIC／TCGA 抽出的 cancer-specific preset。程式公開：是（Docker）。〔論文〕https://doi.org/10.1186/s12859-025-06292-0「MOV&RSim general workflow」「Data-driven presets from COSMIC and TCGA」「Reads simulation」
- 跟真實比了什麼：論文的 case study 是「demonstrate that MOV&RSim functions correctly」的玩具樣本。在全文「real data／compar／statistic」關鍵字內，沒找到模擬輸出和真實腫瘤的統計比較。〔論文〕同上「Case study settings」

### 1.14 CancerSim（Opasic et al.；JOSS）

- 真值：2D lattice agent-based 腫瘤，完整細胞譜系。讀長：只有 read_depth 參數，沒寫 read 模擬方式。程式公開：是，https://github.com/mpievolbio-scicomp/cancer_sim 〔程式〕文件 https://cancer-sim.readthedocs.io/en/latest/include/README.html
- 跟真實比了什麼：文件說模型「abstract, not specific to any neoplasm type」，要使用者自己「against experiments or other models」校準；沒有真實比對。

### 1.15 「TumorSim」「SimClone」

- 「TumorSim」：在 Google 類搜尋「TumorSim tumor genome simulator」內沒找到同名論文；找到的是 Pysim-sv、TNSim、Xome-Blender 等其他工具。
- 「SimClone」：見 1.7（SimClone1000，PCAWG）。

### 1.16 CHESS（Chkhaidze et al. 2019 PLoS Comput Biol）／TumourSimulator（Waclaw et al. 2015 Nature）

- CHESS 真值：空間 cellular automaton，所有細胞的演化軌跡已知；可模擬 punch／needle biopsy 的 bulk 與單細胞 WGS。〔論文〕https://doi.org/10.1371/journal.pcbi.1007243 Abstract、Introduction
- **ABC-SMC 推論：** 摘要統計「initially evaluated on real data」，距離用 Euclidean 與 Wasserstein。〔論文〕同上「Details of the ABC framework」
- 但驗證對象是「34 顆合成腫瘤的參數能否找回」。在全文「real data／patient」關鍵字內，沒找到對真實病人做擬合的結果。〔論文〕同上「Resolving spatial effects with inference」
- 能證明：推論框架在模型內一致。不能證明：模型像真實腫瘤。
- Waclaw 2015：摘要層級說預測的轉移生長速率「consistent with experimentally determined rates … as well as clinical experience」；全文沒讀到，是否有逐顆比對，在本次搜尋內沒查證。〔論文〕https://doi.org/10.1038/nature14971（經 Harvard Gazette、NGDC 摘要）

### 1.17 tumourevo、SCOUT／ProCESS（Caravagna lab）

- **tumourevo 不是模擬器**，是 nf-core 分析流程（VEP、CNAqc、MOBSTER、PyClone、ctree 等）。〔程式〕https://github.com/caravagnalab/tumourevo README 第一句
- **SCOUT**（223 對 tumour–normal WGS，7 種腫瘤）用 **ProCESS**（空間演化＋合成 WGS）產生。真值：clone 祖先、空間、突變過程、治療選擇。讀長：Illumina NovaSeq 150 bp paired-end（專案網站）。allele 計數用 Beta-Binomial。程式公開：是（ProCESS v1.1.0、SCOUT R 套件、process_reproducibility）。〔論文〕https://doi.org/10.64898/2026.06.09.731105（bioRxiv 2026）；〔網頁〕https://caravagnalab.github.io/SCOUT-website/
- 跟真實比了什麼：只看到 TMB 分布和 TCGA 同類腫瘤並排比較（圖 2 圖說「compared with corresponding tumour types from TCGA」），看圖，沒有檢定。其他「recapitulated major genomic features」引用文獻敘述。真實性主要來自輸入：1000 Genomes germline、Cancer Gene Census driver、COSMIC signature、PCAWG／Hartwig 的 CN 景觀。〔論文〕同上 §2.1、圖 2 圖說
- 在全文前 200k 字的「PCAWG／Hartwig／posterior predictive／ABC」關鍵字內，沒找到 VAF 頻譜或 coverage 的真實比對，也沒找到 PPC 或 ABC。
- 註：使用者已把 ProCESS／SCOUT 排除（MEMORY：Simulator scope rule），這裡只當文獻對照。

### 1.18 CloneSig（Abécassis et al. 2021 Nat Commun）

- 真值：四套模擬（DREAM 5 顆、PhylogicSim500、SimClone1000、自己的 CloneSigSim）。CloneSigSim 依 CloneSig 自己的機率圖模型產生資料。程式公開：是，https://github.com/judithabk6/Clonesig_analysis 〔論文〕https://doi.org/10.1038/s41467-021-24992-y「Performance for subclonal reconstruction」
- 跟真實比了什麼：沒有比模擬輸出。真實資料端是把 CloneSig 在 PCAWG 的結果和 TrackSig 等另兩個方法比，看結論是否一致（如吸菸、UV signature 隨時間下降）。〔論文〕同上「Mutational signature changes in the TCGA cohort」
- 限制〔推論〕：CloneSigSim 是「用推論模型本身產生資料」，對自家方法有利；作者因此另用三套外部模擬器。

### 1.19 MOBSTER 的 neutral tail（Caravagna et al. 2020 Nat Genet）

- 真值：合成 120× WGS，150 顆模擬腫瘤（TEMULATOR 類的 branching process；作者 TH、MW 產生）。〔論文〕https://doi.org/10.1038/s41588-020-0675-5 圖 2 說明、Acknowledgements
- 和真實的連結：理論預測中性生長的 subclonal VAF 尾巴是 1/f²（累積 1/f），模型用 Pareto＋Beta 混合；把 MOBSTER 套到 2,566 個 PCAWG WGS，發現大部分 PCAWG 深度不足以看到尾巴，只有較高 coverage（67×）與 purity（74%）的樣本看得清楚。另用 dN/dS 當正交證據：tail 突變沒有 selection 訊號，non-tail 有。〔論文〕同上「Analysis of 2,566 whole-genomes from PCAWG」「Analysis of longitudinal glioblastoma samples」
- 能證明：真實 VAF 分布裡存在模型預測的形狀；dN/dS 是獨立於 VAF 的證據。不能證明：模擬器的樹或 clone 數正確。

### 1.20 Williams et al. 2018 Nat Genet（subclonal selection 的 ABC）

- 真值：stochastic branching process 模擬；用 ABC 擬合真實 VAF 分布。〔論文〕https://doi.org/10.1038/s41588-018-0128-6
- **後驗預測式的檢查（作者沒用 PPC 這個詞）：** 每個真實樣本畫「灰色＝真實 VAF 直方圖；紅線＝500 個後驗樣本模擬的中位直方圖；陰影＝95% 區間」。真實資料：肺腺癌 5 區域高深度 WES、TCGA 大腸癌 WXS、胃癌 WGS 等。〔論文〕同上「Quantifying selection from high-depth bulk sequencing」圖說
- 頻率學派檢定：比理論 M(f) 和真實資料，用 Kolmogorov 距離、Euclidean 距離、曲線間面積、R²；在中性虛無假設、5% 偽陽性下，曲線間面積檢定力最高（67%），R² 最低（61%）。〔論文〕同上 Methods「Testing for Selection in the Frequentist paradigm」
- 能證明：模型能產生和真實 VAF 分布在 95% 區間內相容的資料。不能證明：模型唯一正確（不同演化過程可產生相似 VAF，CHESS 正是在講空間取樣會造成這種混淆）。

### 1.21 演化模式層級：Sun et al. 2017 Nat Genet、Noble et al. 2022 Nat Ecol Evol、Sottoriva et al. 2015 Nat Genet

- Sun 2017：模擬不同演化模式的空間生長，算多區域資料的「between-region subclonal genetic divergence」，訓練分類器，再把真實病人資料「projected … into model space」。〔論文〕https://doi.org/10.1038/ng.3891 Abstract（全文未取得，Europe PMC 只有摘要）
- Noble 2022：空間族群遺傳模型產生四種演化模式；提出量化指標，用指標顯示模型預測和對應空間結構的癌症類型觀察一致。〔論文〕https://doi.org/10.1038/s41559-021-01615-9 Abstract
- Sottoriva 2015：Big Bang 模型的預測（沒有 selective sweep、遠端區域 subclone 混合、多數可偵測 ITH 來自早期）用 15 顆大腸癌、349 個單腺體的資料驗證。〔論文〕https://doi.org/10.1038/ng.3214 Abstract
- 這三篇是本次找到**唯一在演化／樹結構摘要統計上比模擬與真實**的例子；都用多區域或單腺體資料，不是單一 bulk。

### 1.22 Long read：ClairS（Nat Methods 2026）、ClairS-TO（Nat Commun 2025）

- 真值：把 GIAB 兩個人（HG001、HG002）的真實 ONT／PacBio read 依比例混合；A 獨有的 germline 變異當成相對 B 的「somatic」。讀長：真實 long read。程式公開：是。〔論文〕https://doi.org/10.1038/s41592-026-03152-4「Overview of ClairS training data synthesis workflow」；https://doi.org/10.1038/s41467-025-64547-z「Overview of ClairS-TO…」
- 跟真實比了什麼：(a) 合成 somatic SNV 在 purity 100／75／50／25% 的 VAF 分布，和四株真實 cell line（HCC1937、HCC1954、H1437、H2009）的 VAF 分布並排畫（圖 1d、1e），看圖。(b) 下游轉移：只用合成資料訓練（SS）vs 合成＋真實 cell line（SSRS），在真實 HCC1395 上 SNV F1 89.83% → 96.19%。作者說要補「cancer-specific indel length distribution and … mutational signatures」這類只在真實腫瘤才有的特徵。〔論文〕同上
- 能證明：合成資料缺了真實腫瘤的某些特徵，而且缺口大到影響下游方法。這是「train on synthetic, test on real」式的間接真實性指標。不能證明：哪一個特徵是缺口；也沒有 clone tree。
- 其他 long read：nanomonsv 用 NanoSim 產生腫瘤／對照（SV，非 subclonal SNV）；Wakhan 2026 Nat Commun 用黑色素瘤單細胞衍生 subline 的真實 long read 混成 pseudo-bulk。〔論文〕https://academic.oup.com/nar/article/51/14/e74/7201946；https://www.nature.com/articles/s41467-026-75172-9（兩者都只看到搜尋摘要，未讀全文）

### 1.23 跨領域方法參考：SimBench（Cao et al. 2021 Nat Commun，scRNA-seq）

- 不是腫瘤，但是本次找到唯一**系統性量化「模擬 vs 真實」**的框架：35 個真實資料集，定義 13 個資料性質（基因與細胞的分布、mean–variance 關係等），每個性質用 kernel density based 全域雙樣本檢定統計量（KDE statistic）比模擬與真實；另比「生物訊號比例」（DE、DV、DD 等基因比例是否和真實一樣）。〔論文〕https://doi.org/10.1038/s41467-021-27130-w「Schematic of the benchmarking workflow」
- 作者測過幾種統計量，平均相關 0.7，選 KDE 因為單變量與多變量都能用。〔論文〕同上

---

## 2. 三個重點問題的答案

### (1) 同一棵樹／同參數餵兩個模擬器，再和真實資料比

- 找到最接近的：
  - stochasticSim vs BAMSurgeon：同參數、同下游（Mutect2），但比真值，不比真實。（1.4）
  - Wessim vs w-Wessim：同 read 數，兩版和三個真實 WES 的 coverage mode、on-target 比。這是「新舊版本 vs 真實」，但只在 read 層。（1.9）
  - ClairS SS vs SSRS：比的是下游模型，不是模擬器。（1.22）
- 「同一棵 clone tree 餵兩個 clone-tree 模擬器，再和真實腫瘤的計數比」：在 Europe PMC 全文（本文列出的 20 篇）、bioRxiv、arXiv 2402.09599 回顧內，沒找到。

### (2) 後驗預測檢查（PPC）或 ABC 擬合

- Williams 2018：ABC＋500 個後驗樣本的模擬 VAF 直方圖疊在真實資料上（實質上就是 PPC 圖），另有 Kolmogorov／面積等檢定。（1.20）
- CHESS 2019：ABC-SMC，Wasserstein／Euclidean 距離；只在合成資料上驗證。（1.16）
- Sun 2017：真實資料投影到模擬的指標空間。（1.21）
- 在 CONIPHER、Pairtree、PSiTE、HeteroGenesis、MOV&RSim、SCOUT／ProCESS、CloneSig 的論文或 repo（本次讀到的部分）內，沒找到 PPC 或 ABC。

### (3) 樹／演化層級的真實性（不只 read 統計）

- 直接「模擬樹 vs 單細胞或多區域真實樹」的比較：在本次所有來源內沒找到。
- 間接做法：
  - 演化模式摘要統計 vs 多區域真實資料（Sun 2017、Noble 2022、Sottoriva 2015）。（1.21）
  - 方法行為趨勢在模擬與真實腫瘤是否一致（SMC-Het，PD4120 的 consensus 重建當參考）。（1.6）
  - 方法在真實資料上不比專家樹差（Pairtree，B-ALL）。（1.2）
  - 正交訊號（dN/dS）支持模型分出的 tail vs clone（MOBSTER）。（1.19）
- SMC-Het 明說選模擬是因為「沒有深度單細胞金標準，也沒有能配任意樹形的單細胞資料」（1.6）。這是這條路線目前普遍的限制。

---

## 3. 文獻裡出現過的比較做法（按出現次數排，不另取分層名稱）

| 做法 | 例子 | 比什麼 | 怎麼比 | 能證明 | 不能證明 |
|---|---|---|---|---|---|
| 參數從真實病人抽 | CONIPHER、PhylogicSim500、SCOUT | 輸入範圍 | 無比較 | 參數在真實範圍 | 輸出像真實、參數相關性 |
| 用真實 read 當底 | BAMSurgeon、tHapMix、SMC-Het、ClairS | read 層錯誤、coverage | 繼承自真實資料 | read 層像真實 | 突變放法、clone 結構像真實 |
| 摘要統計並排看圖 | w-Wessim、MosaicSim、ClairS-TO、SCOUT TMB | coverage、GC、VAF、TMB | 看圖、摘要數字 | 大致相近 | 「差多少算一樣」沒定義 |
| ABC＋後驗預測圖／距離 | Williams 2018、CHESS | VAF 分布 | 95% 區間、Kolmogorov、Wasserstein | 模型能產生相容資料 | 模型唯一；不同過程可給相似 VAF |
| 演化指標 vs 多區域資料 | Sun 2017、Noble 2022、Sottoriva 2015 | 區域間分歧、演化模式指標 | 分類器投影、一致性 | 演化模式相容 | 單一 bulk 無法用 |
| 方法行為一致性 | SMC-Het、BAMSurgeon、PCAWG 雙模擬器 | 方法排名、深度效應 | GLM、排名穩定 | benchmark 結論可轉移 | 資料本身像真實 |
| 下游轉移（合成訓練→真實測試） | ClairS SS vs SSRS | 真實資料上的 F1 | 數字 | 合成資料有缺口 | 缺口在哪 |
| 多性質雙樣本檢定 | SimBench（scRNA） | 13 個資料性質＋生物訊號比例 | KDE 檢定統計量 | 每個性質的接近程度 | 腫瘤領域還沒人做 |

---

## 4. 對 diplosim 的可能借用（全部是〔推論〕，給方案用，不是結論）

- diplosim 只輸出每個 SNV 的 ref／alt（分 HP1／HP2）計數，所以 read 層比較（coverage、GC、quality）不適用；可比的是計數層與 HP 層的摘要統計。
- 舊版（CONIPHER，無 HP）與新版（diplosim）是同一套樹與 CCF 機制，可照 stochasticSim vs BAMSurgeon 的設計：**同一棵樹、同參數、同 seed 跑兩版，再和同一份真實資料比**。新版能多比的只有 HP 相關統計（例如每個 SNV 的 alt 在 HP1／HP2 的分配、相鄰 SNV 的 HP 一致性）；HP 無關的統計兩版應相同，這本身是一個內部檢查。
- 「差多少算一樣」可借 Williams 2018（後驗預測 95% 區間）或 SimBench（每個性質一個雙樣本統計量），先定好再比。
- 樹層級的真實性，文獻沒有現成做法；HG008 的 119 顆單細胞是少見的資源（SMC-Het 當年說缺的正是這種資料）。但要記得 SMC-Het 與 Pairtree 的例子都顯示，真實端的參考樹本身也是重建，不是真值。
- 真實 long read 有 HP0／unphased、mistag；diplosim 不模擬這些（使用者 2026-11-06）。直接拿真實 BAM 的 HP 計數比，要先把觀測限制從比較中拿掉，否則差異會被歸到錯的原因。

---

## 5. 沒找到／沒查證的清單

- CONIPHER Nature Protocols 全文、HATCHet（MASCoTE）全文、VISOR 全文、PSiTE 補充資料、Sun 2017／Sottoriva 2015／Waclaw 2015 全文：本次沒取得，只看到摘要或 repo。
- 「TumorSim」：Google 類搜尋內沒找到同名工具。
- 「同一棵樹餵兩個 clone-tree 模擬器再比真實」：本次來源內沒找到。
- 「有 clone tree 真值＋long read＋真實比對」的腫瘤模擬器：本次來源內沒找到。
