# ch_simtruth 核對表（2026-12-01）

兩章：`simtruth`「模擬器給的答案，考了哪幾題」（5 張）、`simreal`「模擬器像真實腫瘤嗎」（7 張）。
只講公開模擬器與文獻；不含 diplosim、haploclone、HG008、週會方案。

證據層級：
- 〔程式〕本次重讀的程式，`檔案:行號`＠commit。本機 submodule：`research/simulation_pipeline_research/upstream/`（pearsim `f22db48`、pairtree `13e33dd`、TRACERx_simulation_tool `facd2d7`）。
- 〔論文〕本次回原文找到的句子；原文位置寫在後面。本機全文在 `research/literature/papers/<ID>/`。SCITE、OncoNEM 全文用 `tools/lit_fetch_paper.py` 抓到 scratchpad（PMC4858868、PMC4832472），沒進 repo。Lai 2024 從 arXiv PDF 讀（scratchpad）。
- 〔筆記〕本 repo 的調查筆記 `notes/10`、`notes/11`、`notes/12`、`12_sim_truth_survey/A–E`。筆記裡標「主 agent 抽查過」的行號比較可靠；其餘是子代理回報，本次沒有重抓，屬線索。
- 怎麼知道的：都是「讀程式」或「讀論文的方法段」；不是再分析，本章沒有本 repo 自己算的數字。

## simtruth:1 答案寫了七種，評分幾乎只用三種

| 元素 | 來源 | 怎麼知道 |
|---|---|---|
| 評估幾乎只用樹、SNV→clone、clone 比例 | 〔筆記〕`notes/12` §1 結論 1（約 60 個方法，A–E 五組） | 跨方法整理；屬整理者判斷，不是單篇論文的結論 |
| SMC-Het 評分程式只讀樹、SNV→node、purity，不讀 CN、phase | 〔筆記〕`12_sim_truth_survey/E_benchmarks.md` §1.3：`smc_het_eval/gentruth.py:10-39,62-90,142-171@fa67302`；「CN 事件、phase … 評分檔案不含」 | 子代理讀程式；本次沒重抓 |
| CONIPHER 模擬器的 CHR／POS 是事後標籤 | 〔程式〕`TRACERx_simulation_tool/src/conversion.py:11`（`assign_chr_pos_correct` 在轉檔時才呼叫）、`:35-44`（依染色體長度抽 chr，位置 `randint` 均勻）＠facd2d7 | 直接讀程式：模擬流程內沒有讀 CHR／POS 的步驟 |
| CN、purity 常直接當方法輸入 | 〔論文〕PhyClone 2025（M01）：合成資料的 CN、purity 是真值輸入（`12_sim_truth_survey/A_bulk.md` §1 第 4 點）；〔程式〕CONIPHER `conversion.py:21-25` 把 CN_A、CN_B、ACF（purity）寫進給方法的 `_TX` 表 | 讀程式 |

## simtruth:2 四種評分方式

| 元素 | 原文 | 位置 |
|---|---|---|
| PhyClone 指標 V-measure、AD F-score、LPR、RRE | "V-measure: a metric for measuring clustering accuracy"；"Ancestor–descendant F-score (AD F-score)"；"Log perplexity ratio (LPR)"；"Relationship reconstruction error (RRE)" | M01 `fulltext.md` §2.4.3（行 349–403） |
| PhyClone 沒有 clone 數、整棵樹完全正確的指標 | §2.4.3 只列上述四項 | 〔推論〕讀完該節 |
| SCITE 數接錯 parent | "We quantified the difference between the inferred trees and the true tree by counting how often a node has the wrong parent" | SCITE16 Results「Accuracy of tree inference」 |
| SMC-Het 子挑戰 | "sc1A, purity; sc1B, subclone number; sc1C, SNV cellular prevalences (CPs); sc2, clusters of mutations; sc3, phylogenies" | T-12（M07 `pmc_fulltext.txt`）Results 第 1 段 |
| MEDICC2 樹距離 | "generalized Robinson-Foulds distance"；"regular Robinson-Foulds distance … and the Quartet distance" | T-11（B05 `fulltext.md`）Results／Methods |
| 只有 PhyloWGS、PICTograph、TUSV-ext、DeCiFer 報 clone 數（bulk 組） | 〔筆記〕`notes/12` §1 結論 4 | 子代理讀 13 個 bulk 方法；只限該組 |
| 「很少論文報整棵樹完全正確」 | 〔筆記〕`notes/12` §1 結論 3（CITUP 程式有 `correct_tree` 但只讀摘要；Canopy2 報 Z 完全正確次數） | 跨方法整理 |
| 「pair 分數高、樹仍錯」 | 原文沒有分析；本圖寫成「推論，示意」 | 推論 |

## simtruth:3 12 個來源的矩陣

符號判定（● 輸出且評分用、○ 有輸出沒評、– 沒有）：

| 方法 | 依據 | 層級 |
|---|---|---|
| PhyClone | M01 §2.4.3 四個指標；CN 是 per-SNV 抽的真值輸入（〔筆記〕`notes/12_sim_truth_survey/A` §1） | 論文＋筆記 |
| Pairtree | 〔程式〕pearsim `simulator.py:16-27`（樹，μ=0.75）、`:44-67`（η Dirichlet、φ=Zη）、`:262,275,279`（`ssm_phases`）、`:291`（ω 固定 0.5）、`:400-416`（truth 欄位）＠f22db48；〔程式〕pairtree `comparison/mutphi.py:13-26`（LPR 用 var/total reads 與 φ）＠13e33dd。576 份 C=0：〔筆記〕`notes/12_sim_truth_survey/A` §2 | 程式 |
| CONIPHER | 〔程式〕`eval/eval_functions.ipynb`：`eval_clustering_`、`eval_mutation_descendant_accuracy`、`eval_presabs`、`get_truncal_branch`、`eval_noise`；CN 寫入 `conversion.py:21-25` | 程式 |
| SMC-Het | sc1–sc3（上表）；read 依 phase 切：T-12 Methods "aligning a high-depth (300×) Illumina paired-end publicly available BAM file (Genome in a Bottle GM24385)"；S-04（T22 本機全文）"reads from the phased genomes were further split into individual subpopulations" | 論文 |
| SCITE | SCITE16（同上）；輸入是 0/1 矩陣（Results「Accuracy of tree inference」：simulated random mutation trees with attachments uniformly） | 論文 |
| OncoNEM | ONCONEM16："clustering performance was assessed using the V-measure, whereas the overall tree reconstruction accuracy was measured using the pairwise cell shortest-path distance"（Results「Simulation studies」） | 論文 |
| MEDICC2 | 樹距離同上；haplotype-specific CN 真值當輸入〔筆記〕`C_cn.md` 總表 | 論文＋筆記 |
| Pharming | M04 `fulltext.md`："(a) cell placement accuracy, (b) CNA tree recall, (c) SNV tree recall, (d) genotype similarity and (e) SNV loss F1"；輸入含 "allele-specific copy number profiles"；CNA tree recall 用 haplotype CN：〔筆記〕`notes/12` 結論 5 | 論文＋筆記 |
| SISTEM | 〔筆記〕`C_cn.md` §SISTEM：補充 S.10 用 NRFD、clone F1；allele 0／1、read count 是輸出 | 筆記（S-01 只讀摘要） |
| PhylEx | M06 `fulltext.md`："We used V-measure and the ancestral reconstruction error given in Eq. (14) as evaluation metrics"；CN 輸入刻意取整不準：〔筆記〕`D_multi_longread.md` §2 | 論文＋筆記 |
| BitPhylogeny | M08 `fulltext.md`："consensus node-based shortest path distance"；V-measure 與 pattern→clone：〔筆記〕`D_multi_longread.md` §1（M08 L46–52、L137–140） | 論文＋筆記 |
| B04、B10 | B04 `fulltext.md`、`supplement.txt` 搜 "simul" 0 筆；B10 `fulltext.md` 搜 "simulat" 0 筆 | 關鍵字搜尋（L5：只限這兩檔、這個關鍵字） |
| B10 92 對 | "The occurrence order of a total of 92 SNV pairs was directly resolved by long reads. The 61 SNV pairs were assigned to the same single clone population of the PyClone result." | B10 Fig. 圖說（clone 結構驗證） |

## simtruth:4 「落在哪一條」：有寫下，沒有考

| 元素 | 來源 |
|---|---|
| pearsim 每顆腫瘤抽 Dirichlet(5,5)，每個 SNV 照比例選 phase | 〔程式〕`simulator.py:262`（`phase_probs = np.random.dirichlet(alpha = ploidy*[5])`）、`:275`＠f22db48。注意作者實際用 `0b9b249`（`upstream/SOURCE.md`），本次讀的是最新版 |
| 算 read 數時固定 0.5 | 〔程式〕`simulator.py:291-292` |
| CONIPHER 只在 A 份記突變拷貝 | 〔程式〕`evolution.py:165-178`＠facd2d7：`gain_A` 會加突變拷貝 `cn_mut(x)`，`gain_B` 不加；`loss_A` 會減突變拷貝 |
| SISTEM allele 0／1、HeteroGenesis PH、SMC-Het phase pool、CellCoal true_hap | 〔筆記〕`notes/12` 結論 5；SISTEM `genome.py:68-82`、HeteroGenesis `heterogenesis_vargen.py:281-285` 為主 agent 抽查（`notes/10`） |
| 評 SNV 在哪一條：沒找到；只有 Pharming、CNETML 評 CN 的 haplotype | 〔筆記〕`notes/12` 結論 5、§2「能支持／不能支持」。範圍：約 60 個方法與 benchmark 的主文、部分補充、公開程式 |
| CellPhy、ScisTree2 只評 unphased genotype 和樹形 | 〔筆記〕`B_sc_snv.md` 一句話結論 |

狀態標「還不知道」：因為補充資料多數沒讀。

## simtruth:5 read 層的答案

| 元素 | 原文／來源 |
|---|---|
| Qi 2019 | "If two mutations are observed together on a long read, then one mutation is ancestral to the other."（T81 `fulltext.md` 第 141 行） |
| BitPhylogeny 每筆 8 位點 0/1 pattern，代表 read 或 cell；沒有 depth、CN | 〔筆記〕`D_multi_longread.md` §1（M08 L45–46）。圖中三條 pattern 是示意 |
| 11 個多模態／long read 來源沒有用 read→haplotype 真值評樹 | 〔筆記〕`D_multi_longread.md`「一句話結論」 |
| B10 92 對、61 對 | 見上表 |
| 「沒同在一條 read 不代表不同 clone」 | 推論 |

## simreal:1 SNV 座標從哪裡來

| 元素 | 來源 |
|---|---|
| 四種放法與工具歸類 | 〔筆記〕`notes/10` §1 結論 3、§2 總表 |
| CONIPHER 依染色體長度抽、位置均勻、事後貼 | 〔程式〕`conversion.py:35-44`＠facd2d7 |
| 座標會影響 CN 或 haplotype 的只有 SISTEM、HeteroGenesis、SMC-Het、TNSim（clone-tree 模擬器中） | 〔筆記〕`notes/10` 結論 2 |
| MosaicSim kataegis 每個 C 0.8 機率、沒有距離參數 | 〔筆記〕`notes/10` 結論 5（`sim.py:103-140,327-362`，主 agent 抽查過 `sim.py`） |
| ClonalSim、CloneSig 座標是標籤 | 〔筆記〕`notes/10` 結論 1（子代理回報） |
| 圖中星星位置 | 示意 |

## simreal:2 落在哪一份

| 元素 | 來源 |
|---|---|
| SISTEM、HeteroGenesis 依份數加權 | 〔筆記〕`notes/11` 結論 2、§3（`genome/genome.py:68-85`、`heterogenesis_vargen.py:281-285`，後者主 agent 核對） |
| SMC-Het 每 node 每染色體剛好一半 | 〔筆記〕`notes/11` §3：`bin/make_yaml_het.pl:240-244`（主 agent 核對）——`snv_a`、`snv_b` 用同一公式 |
| TNSim `BB_RATE = 0.33333` | 〔筆記〕`notes/11` §3：`TumSim(v3.0).cpp:27,217-222`＠5d20fae（主 agent 核對）。論文只有摘要（TNSIM18） |
| pearsim、CONIPHER | 見 simtruth:4 |
| 都沒有 cis 成簇、都獨立 | 〔筆記〕`notes/11` 結論 2 |
| 一次事件同時改兩份不符一般機制 | 推論（`notes/11` §3 也標推論） |
| 四個工具都不分父母、沒有 Xi 差異 | 〔筆記〕`notes/11` 結論 3 |
| 真實 kataegis：21 個乳癌中 13 個、多數在同一條親代染色體 | 沿用網站圖 events:4 的引用 E4-02（Nik-Zainal 2012） |
| 「沒有生物依據、沒有真實驗證」 | 〔筆記〕`notes/11` 結論 5 |

## simreal:3 四個用座標的模擬器 vs 假說

格子取自 `notes/11` §2 對照表（逐格對應）：

| 列 | SISTEM | HeteroGenesis | SMC-Het | TNSim |
|---|---|---|---|---|
| 樹怎麼來 | 符合（birth–death＋driver） | 部分（使用者給） | 部分（51 棵人工設計） | 部分（使用者串） |
| 天擇 | 符合 | — | —（CP 抄自真實腫瘤，間接） | — |
| 區域突變率 | 不符（均勻） | 不符（均勻） | 部分（signature＋RT） | 部分（只有高密度區） |
| 落在哪一份 | 表中只描述，沒給符合與否；本圖標「部分」：兩份機會相等但獨立、無 cis | 同左 | 同左 | 不符（1/3 兩份同時） |
| 父母、chrX | —（表內 —） | 不符（預設不含 chrX） | —（2024 排除 X、Y） | — |
| CN 和 SNV 先後 | 部分 | 符合 | 部分 | 不符 |

「落在哪一份」那列是本章的判斷，不是 `notes/11` 的原判定。SISTEM 原句 "SISTEM uses constant mutation rates across lineages"（論文 Discussion 第 2 段，`notes/11` §3 轉引；S-01 本 repo 只讀摘要，未重抓）。

## simreal:4 clone 比例、truncal 比例、枝長

| 元素 | 來源 |
|---|---|
| Pairtree Dirichlet(α=0.1) | 〔程式〕pearsim `simulator.py:49`；`--alpha 0.1` 見 `notes/09` §Pairtree（576 份驅動腳本） |
| 「理由是可解析性」 | 〔程式〕`simulator.py:52-56,59-65` 註解（enumeration 需要明確的 φ 順序、避免 η=0）。原句：「we want enumeration to be able to recover the true tree」 |
| MACHINA < 0.1 歸零 | 〔筆記〕`notes/09` §MACHINA：`simulation.cpp:155-185`（子代理回報） |
| SISTEM < 5% 刪掉 | 〔筆記〕`notes/07` §樹大小：`min_mut_fraction` 預設 0.05，小 clone 合併或刪除（L205–251） |
| CONIPHER truncal：預設 0.5；批次從病人表抽 < 0.90 | 〔程式〕`simulate.py:20`（`prop_truncal_snvs=0.5`）、`make_simulation.py:92`（`data[feature] < 0.90`）＠facd2d7 |
| CONIPHER 參數多半分開抽、gain／loss 成對 | 〔程式〕`make_simulation.py:89-98`（每個 lambda 各自 `np.random.choice`；`cna` 一次取同一病人的 %PosGained、%PosLost） |
| SMC-Het 5 類摘要參數 | "the only information used to design them from real tumours was: (i) purity, (ii) number of subclones, their CCFs and branching or linear relationship, (iii) number of clonal and subclonal CNAs, (iv) number of SNVs per subclone, and (v) proportions of detected trinucleotide signatures."（M07 `supplement.txt`，Supplementary Note 2） |
| 1/f 尾巴在有選擇的 subclone 也存在 | E1-04："as neutral mutations continue to accumulate within each subclone, the 1/f tail is also present in tumours with selected subclones"（`claims/` 已核對） |
| 尾巴要夠深才看得到 | E1-09，沿用網站圖（ch_b 的 VAF 尾巴圖）的引用 |
| 沒找到支持 Dirichlet 比例分布的資料 | 〔筆記〕`sim_standards_2026-11-19/summary.md` 逐項表「clone 比例」：H 報告 §1「搜尋範圍內沒找到」 |
| 圖中長短 | 示意 |

狀態標「還在爭論」：中性尾巴的解讀在網站其他圖已標爭論。

## simreal:5 模擬器怎麼證明自己接近真實

| 元素 | 來源 |
|---|---|
| 五種做法、各能證明／不能證明 | 〔筆記〕`sim_validation_methods_2026-11-18/subagent_reports/A_simulator_papers.md` §3 表；「能／不能證明」是整理者判斷 |
| 「多數模擬器沒有比輸出，真實主要來自輸入」 | 同上 §0 結論 1 |
| CONIPHER 參數從病人表抽 | 〔程式〕`make_simulation.py:11,32,89-98` |
| HeteroGenesis 79.7%、28× | 〔筆記〕`notes/11` §3 轉引論文 §3.2："79.7% of bases aligning on or near target and a mode coverage of 28x"；S-03 本 repo 只讀摘要，本次沒重抓 |
| Williams 2018 後驗預測 | "Grey bars are the data, solid red lines indicate the median histograms from the simulations that were selected by the statistical inference framework (500 posterior samples), shaded areas are the 95% intervals."（T51／E1-04 `fulltext.md`，多區域肺癌圖說） |
| Lai 2024 建議第一條 | "1. Standardize Simulation Methods: … the field needs widely accepted protocols for how simulation tools should be used"（arXiv 2402.09599 PDF，Recommendations） |
| BAMSurgeon、MosaicSim 歸類 | 〔筆記〕A 報告 §1.5、§1.12（S-05 只讀摘要；MosaicSim 論文本次沒重抓） |

## simreal:6 SMC-Het 並排跑

全部來自 S-04（Salcedo 2020；全文在本機 `papers/T22_salcedo_scoring_standards_2020/fulltext.md`）：

- "We therefore simulated five tumors derived from different tissue types (prostate, lung, chronic lymphocytic leukaemia, breast and colon) from published subclonal structures"
- "a real tumor (PD4120) sequenced at 188x coverage with a high-quality consensus subclonal reconstruction based on the full-depth tumor41 as the gold-standard"
- "down-sampled … 8x, 16x, 32x, 64x and 128x"
- "four algorithms (MuTect42, SomaticSniper43, Strelka44, and MutationSeq45)"；"two algorithms (PhyloWGS13 and DPClust6)"
- "each additional doubling in read-depth increasing reconstruction score by about 0.1"（"in both the simulated and real tumors"）
- "for the real high-depth tumor, DPClust significantly outperformed PhyloWGS in SC1, while PhyloWGS was superior in SC2 (Supplementary Table 4)"
- "MutationSeq performed much better on with the real tumor than with simulated tumors"
- "While single-cell sequencing could provide ground truth, it has pervasive errors"；"the lack of single-cell sequencing data that match arbitrary tree structures"
- 「GLM 估因子效果」：〔筆記〕`sim_validation_methods_2026-11-18/summary.md`「SMC-Het 怎麼比」段。原文 "GLM" 字樣本次沒逐字重抓。

## simreal:7 資料像，不代表演化對

| 元素 | 原文 | 位置 |
|---|---|---|
| 1,919＋1,919 模擬、AUC 0.42、53.5% | "with 53.5% false positive neutral calls in non-neutral tumors … and an area under the ROC curve of 0.42 for the classification of 1,919 neutral and 1,919 non-neutral tumors" | E1-02 `claims/` 已核對 |
| R² 既非必要也非充分 | "R2 > 0.98 for M(f)∝1f is neither a necessary nor a sufficient property of neutrally evolving tumors" | E1-02 |
| CHESS 空間漂移造成突變群 | "there is an overrepresentation of a cluster of mutations that is only due to spatial drift and not selection" | E1-08 `claims/` |
| Williams 2018 後驗預測 | 見 simreal:5 | E1-04 |
| 同一份 bulk 對應多棵樹 | 沿用網站圖 seeing:9；T81 "median of 3 solutions per patient" | T81 第 134 行 |
| 魚形圖、直方圖 | 示意，不是任何論文的資料 |

## 沒解決的

- SISTEM（S-01）、HeteroGenesis（S-03）、TNSim（TNSIM18）、BAMSurgeon（S-05）本 repo 只有摘要；它們的程式行為取自 `notes/10`、`notes/11`（部分行號主 agent 抽查過，其餘子代理回報）。
- 12 個來源矩陣中，SISTEM、PhylEx、BitPhylogeny、MEDICC2 的「有輸出沒評」格，部分靠 `12_sim_truth_survey` 子代理讀程式的結果，沒有逐格重抓。
- 「沒找到用 SNV-HP 真值評樹的論文」只限查過的約 60 個方法；補充資料多數沒讀。
- pearsim 的 phase 規則讀的是最新版 `f22db48`；作者實際用的 `0b9b249` 沒有逐行比對這一段。
