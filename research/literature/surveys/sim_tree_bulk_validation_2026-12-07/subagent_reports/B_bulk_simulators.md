# B：有 clone tree 真值的 bulk 模擬器，作者怎麼證明「像真的」

調查日：2026-12-07。範圍：建樹方法論文附帶的 bulk 模擬器，加上 SMC-Het、PCAWG 兩個 benchmark 的模擬器。
排除：ProCESS、SCOUT、clonesim、VISOR、PSiTE（使用者已排除）。

標記：
- 〔論文〕：附章節或行號。本機全文路徑寫在各節。
- 〔程式〕：`檔案:行號`。本機 submodule 在 `research/simulation_pipeline_research/upstream/`。
- 〔前次調查〕：沿用本機已寫的調查，本次沒重讀原文。來源是 `simulation_pipeline_research/notes/12_sim_truth_survey/A_bulk.md`（下稱 A_bulk）和 `literature/surveys/sim_validation_methods_2026-11-18/subagent_reports/A_simulator_papers.md`（下稱 A_sim）。
- 〔推論〕：本文判斷，不是作者結論。

兩個問題分開寫：
- **逼真度**：模擬出來的樹或資料像不像真實腫瘤。
- **重建能力**：方法能不能從模擬資料推回真值樹。

## 1. 結論

1. **沒有一個模擬器把「模擬出的樹分布」和真實腫瘤的樹分布做統計比較。** 比較對象包括樹形、clone 數、truncal 比例、枝長。在本文列的 14 個來源內都沒找到。〔論文＋推論〕
2. **作者讓模擬「像真的」，靠三種做法，都在輸入端：**
   - 從真實隊列抽參數：CONIPHER 抽 TRACERx421；PhylogicSim500、SimClone1000 抽 PCAWG。
   - 照真實腫瘤的重建樹設計：SMC-Het 的 51 顆，其中 25 顆 PCAWG、16 顆文獻。
   - 用真實 read 當底：SMC-Het 的 BAMSurgeon＋GIAB 短讀長。
   其餘幾個沒有真實依據，只用 Dirichlet、Prüfer 等隨機樹：pearsim、Sapling、PhyClone FS-CRP／TSSB、CITUP、Canopy、PhyloWGS、LICHeE、CALDER。
3. **bulk 資料層的「模擬 vs 設計值」檢查只有 SMC-Het 2020 做過。** 它比 trinucleotide、CCF、logR、BAF 的觀測值和設計值。比的是模擬和設計，不是模擬和真實。〔論文〕
4. **最接近「逼真度」的證據是「方法行為」的一致性，不是資料的一致性：**
   - SMC-Het 2020：真實腫瘤 PD4120 和模擬腫瘤上，深度效應與方法排名一致。
   - PCAWG 2021：方法間相似度矩陣在 2,658 個真實樣本和 965 個模擬樣本上並排比較。
   這類比較只能說 benchmark 的結論可能轉移到真實資料，不能說樹或資料像真實。〔論文＋推論〕
5. **依據資料全部來自短讀長 WGS／WES 或 targeted。** 讀長是 Illumina，癌種以肺（TRACERx）、PCAWG 泛癌、B-ALL、乳癌為主。沒找到 long read 依據。〔論文〕

## 2. 總表

「重建指標」只列名稱，定義見 A_bulk。

| 模擬器（論文） | 樹的逼真度證據 | bulk 資料的逼真度證據 | 參數來源 | 依據資料的癌種／讀長 | 重建指標 |
|---|---|---|---|---|---|
| TRACERx_simulation_tool（CONIPHER 2024；MyClone、PhyClone 借用） | 無比較。truncal 比例從 TRACERx 抽；樹大小 n_nodes 由均勻分布抽，**沒用**表中的 NClusters | 無比較。coverage、purity、SNV 數、gain／loss 從表抽 | 病人摘要表（各欄位多數獨立抽） | NSCLC（TRACERx421）／Illumina 多區域 WES | ARI、descendant accuracy、truncal sensitivity 等 |
| pearsim（Pairtree 2022；Orchard 2024、PhyClone 借用） | 無比較。clone 數 3／10／30 引文獻當「可分辨數」依據；作者稱「realistic, diverse, and resolvable」，細節在 SI | 無。固定深度 Binomial | 手設網格 | 引用 50× WGS（泛癌）、B-ALL 高深度多樣本／短讀長 | VAF loss（LPR）、relationship error |
| SMC-Het 2020（Salcedo，BAMSurgeon 擴充） | 無統計比較。5 顆樹照已發表的 prostate、lung、CLL、breast、colon 結構設計 | 模擬 vs 設計值：trinucleotide、CCF、logR、BAF。另有真實 PD4120 並排，看方法行為 | 文獻樹＋GIAB 真實 read | 5 癌種＋PD4120 乳癌／Illumina WGS | SC1–SC3 指標（purity、subclone 數、CP、co-clustering、AD 矩陣） |
| SMC-Het 2024／2025（Salcedo，51 顆） | 樹照 PCAWG 手工重建（25）、文獻（16）、PD4120 變體（10）設計。只取超參數 | 同上框架；作者寫「previously reported and validated」 | PCAWG＋文獻樹的超參數＋GIAB read | 十餘癌種／Illumina 300× GIAB | 同上；另加 neutral tail 敏感度 |
| PhylogicSim500（PCAWG 2021） | 無比較。subclone 數固定集合 {0–4}／{2–4} | CN profile 從 853 個 PCAWG 樣本抽；其他固定分布 | PCAWG CN＋固定分布 | PCAWG 泛癌／Illumina WGS | clonal fraction、cluster 數、RMSE |
| SimClone1000（PCAWG 2021） | grid 包住 PCAWG 範圍（kmeans 分組），非分布比較 | coverage 固定 PCAWG 平均 48.47×；purity kmeans 6 群 | PCAWG 摘要統計 | PCAWG 泛癌／Illumina WGS | 同上；另並排真實 vs 模擬的方法相似度 |
| PhyloWGS 2015 | 無。φ 值手寫（Table 3） | 無。Poisson 深度＋Binomial | 手設 | TCGA benchmark 4（HCC1143 混合，真實 read）另做真實資料驗證 | cluster 數差、co-clustering AUPRC |
| Canopy 2016 | 無。手寫樹與 P（SI Table S4） | 無 | 手設 | 真實驗證用 MDA-MB-231 單細胞衍生株（乳癌） | Z 錯標比例、P 的 RMSE、purity |
| LICHeE 2015 | 無比較。分支演化模型，P_SSNV 0.15 等機率；「localized sampling」模仿空間取樣 | 無 | 手設 | 真實驗證：ccRCC、HGSC、乳癌 xenograft（含單細胞） | AD／Sib 類 pairwise 指標 |
| CALDER 2019 | 無比較（前次調查）。agent-based branching 模擬 | 無 | 手設 | 真實：CLL | tree error、presence error |
| CITUP 2016 | 只讀摘要，未知 | 程式：頻率＋高斯誤差，無 read | 程式預設 | 未讀 | correct_tree 等 |
| SPRUCE 2016 | 無 | 無 | 手設 | 真實：CLL077、前列腺 | concordance、recall |
| Sapling 2024／2026 | 無。Prüfer 隨機樹＋Dirichlet | 無。Poisson(100)＋Binomial | 手設 | 真實：TRACERx 100 肺癌（作者 cluster） | backbone 近似比、與 Pairtree／Orchard 比 |
| MyClone 2025 | 無。用 cfdna-wgs 模擬框架與 TRACERx 工具 | 無。「參考」臨床 targeted 特徵設深度 2,000× | 手設＋TRACERx 工具 | 真實：乳癌 xenograft（SA494 單細胞） | V-measure、CCF 誤差 |
| PhyClone 2025 FS-CRP／TSSB | 無。prior 抽樹，prevalence 均勻分布 | 無。固定深度 1000，CN 1/1（TSSB） | 手設 | 真實：HGSOC 3 病人（McPherson 2016） | V-measure、AD F-score、LPR、RRE |

## 3. 各模擬器

### 3.1 TRACERx_simulation_tool（CONIPHER；Grigoriadis 2024 Nat Protoc）

**輸入：參數從病人摘要表抽。**
- 抽什麼：
  - `make_tx_simulations()` 讀 `../data/TRACERx_data.tsv`。〔程式〕`src/make_simulation.py:11`
  - 從表抽 NSamples、NMutations、%MutTruncal、gain／loss、%GainTruncal、%LossTruncal、Purity、Coverage、WGD。〔程式〕`src/make_simulation.py:32`、`:90-98`
- 這張表的狀態：
  - 2024-01-08 由 commit `8e84fb7` 換成真實病人表：1,369 列、383 位病人、ID 為 CRUK0001 等。〔程式＋實測〕
  - Zenodo 資料（2022）當時用的是哪張表，無法確認。見 `notes/05_OTHER_SIMULATORS.md`。
- 抽法的限制（都是〔程式〕）：
  - **樹的大小不是從真實資料抽。** 表有 `NClusters` 欄，但程式沒用。`n_nodes` 依 sample 數分組，從均勻分布抽 [8,16)、[12,24)、[22,30)。〔程式〕`src/make_simulation.py:30, 38`
  - truncal 比例只從 <0.90 的病人抽。〔程式〕`:92`
  - purity 只取 >0.2 的病人值，並抽兩個值當上下限。〔程式〕`:90`
  - mutation loss 比例 0.10–0.25 和 noise 0.05–0.10 是固定範圍，不是資料。〔程式〕`:39-40`
  - 每 sample 的 clone 數固定 3–8。〔程式〕`:51-52`
  - 各參數多數各自獨立抽，跨欄相關不保留。只有 gain／loss 成對抽。〔程式〕`:95-96`
- README 自稱目的是「create realistic evolutionary simulations」。〔程式〕`README.md:48`

**輸出：沒有和真實資料比較。**
- 評估 notebook 只比重建和真值。〔前次調查〕A_sim §1.1
- Nature Protocols 的 Supplementary Methods 4 沒讀到。〔前次調查〕

**能支持什麼：** 部分參數落在 TRACERx 觀察過的範圍內。
**不能支持什麼：** 樹形、clone 數、輸出的 VAF 分布像真實。〔推論〕

**依據資料：** NSCLC，多區域 WES，Illumina。
**實測副作用：** 真值 clone 過細，中位數 19 個 node，但 PyClone-VI 只分出 8 群。〔前次調查〕`notes/05_OTHER_SIMULATORS.md`「CONIPHER 真值 clone 過細」

### 3.2 pearsim（Pairtree，Wintersinger 2022 Blood Cancer Discov，PMC9780082）

**樹的設定**
- 每個新 node 以 0.75 機率接在前一個 node 下，所以樹偏線性。〔程式〕`pearsim/simulator.py:16-27`
- η ~ Dirichlet(α)；576 份用 α=0.1。〔程式〕`simulator.py:49`
- 程式註解提過「leaves 應更 peaked」的想法，但那行已註解掉。〔程式〕`simulator.py:51-54`

**clone 數的依據**
- 作者引文獻說明 subclone 數的選擇：「Three subclones are the most that can typically be resolved at WGS read depths of 50x … ten subclones are often discernible … 30 was the approximate maximum we could resolve in the high-depth, many-sample B-ALL data」。〔論文〕Methods「Selecting Comparison Methods and Generating Simulated Data」
- 這是「方法能分出幾群」的依據，不是「真實腫瘤有幾個 clone」。〔推論〕

**作者稱「realistic」**
- 原句：「We designed the simulation process to generate realistic, diverse, and resolvable clone trees (see Supplementary Information)」。〔論文〕同上
- 作者另外排除 30／100 clone 配 1／3 sample 的組合，理由是「unrealistic」：39% 以上的 subpopulation 頻率會 <1%（Supp Fig S20）。〔論文〕同上
- 這個「realistic」是指可分辨性，不是和真實樹比較。〔推論〕
- SI 沒讀。

**bulk 資料層**
- 固定深度 T，Binomial 抽計數，沒有 overdispersion。〔程式〕`simulator.py:69-75`
- 和真實資料的比較：沒找到。〔論文：主文〕

**真實資料（重建能力，不是逼真度）**
- 14 位 B-ALL 病人，以專家樹的 MAP φ 當 baseline，比 VAF loss。〔論文〕

**依據資料：** B-ALL 高深度多樣本、50× WGS 的文獻，短讀長。

### 3.3 Orchard 2024（PLoS Comput Biol）

- 直接用 pearsim 產生 90 份資料：「We used the Pearsim software … to generate 90 simulated mutation trees … These simulations all adhere to the ISA」。〔論文〕M12 fulltext L79
- 沒找到逼真度的論述或比較。〔論文：在 `realistic|real data` 關鍵字內〕
- 真實資料：14 B-ALL，比專家 subclone 的 ARI。〔論文〕L8、L102

### 3.4 SMC-Het 2020（Salcedo et al. Nat Biotechnol，PMC6956735；本機 T22）

**為什麼用模擬**
- 原句：「unavailability of deep single-cell DNA sequencing data as a gold-standard, the lack of single-cell sequencing data that match arbitrary tree structures」。〔論文〕T22 L66

**怎麼讓 read 層像真的**
- 用 GIAB trio 的真實 Illumina read。
- 依 phase 分 read pool，用調整 read 數的方式模擬 CN。
- 原句：「To correctly simulate a tumor, it is critical that genetic variants - both somatic and germline - are fully phased, as they are in real genomes」。〔論文〕L82–86

**樹怎麼設計**
- 5 顆樹「derived from different tissue types (prostate, lung, CLL, breast and colon) from published subclonal structures」。〔論文〕L108

**資料層驗證：比設計值，不是比真實。**
- 原句：「Each of the simulated features was verified by comparing simulated to designed values … trinucleotide context …, cancer cell fraction … and copy number segment logR ratios and B-allele frequencies」。〔論文〕L104，Fig. 4

**方法行為：比真實腫瘤。**
- 加入一顆真實腫瘤 PD4120（188×），以 consensus 重建當參考。〔論文〕L108
- 一致的地方：
  - 深度每加倍，分數約升 0.1，「in both the simulated and real tumors」。
  - DPClust 在 SC1 較好、PhyloWGS 在 SC2 較好，真實與模擬一致。
  〔論文〕L120–124
- 不一致的地方：「MutationSeq performed much better on with the real tumor than with simulated tumors」。〔論文〕L120
- 作者沒有討論這個不一致代表模擬的哪裡不像。〔推論〕

**另一個例子：選擇訊號。** 用 3D 生長模擬器的 VAF 當輸入，確認從模擬 BAM 能推回選擇參數。這是內部一致性檢查。〔論文〕L102

**依據資料：** 5 癌種文獻樹＋PD4120（乳癌），Illumina WGS。

### 3.5 SMC-Het 2024／2025（Salcedo et al. Nat Biotechnol，PMC11994449；本機 T21／M07 同一篇）

**樹的來源**
- 原句：「We designed 51 realistic tumor tree topologies … 16 … inspired by published phylogenies, 25 were based on manually reconstructed PCAWG trees and 10 were special theoretical cases based on … PD4120」。〔論文〕T21 L211
- PCAWG 樹用 DPClust＋Battenberg、pigeonhole、mutation-to-mutation phasing 手工建。「When multiple tree topologies were possible, we picked one at random … while balancing branching and linear topologies」。〔論文〕L213
- 所以 branching／linear 的比例是作者刻意平衡的，不是真實比例。〔推論〕

**從真實資料只取超參數**
- 原句：「the only information used to design them from real tumours was: (i) purity, (ii) number of subclones, their CCFs and branching or linear relationship, (iii) number of clonal and subclonal CNAs, (iv) number of SNVs per subclone, and (v) proportions of detected trinucleotide signatures」。〔論文〕M07 supplement.txt L159–163

**逼真度論據：引用前作，沒有新的比較。**
- 原句：「This extensive simulation framework has been previously reported and validated, first for somatic SNVs, then for somatic SVs and finally for subclonal populations」。〔論文〕supplement L164–166
- 實際引用的是 2015 SMC-DNA（BAMSurgeon）和 2020 SMC-Het，也就是 §3.4 的「比設計值」與「PD4120 並排」。〔推論〕

**循環性檢查**
- PCAWG 來源 25 顆的 sc1A 平均 0.893，非 PCAWG 16 顆是 0.889。作者據此稱設計方式沒影響分數。〔論文〕supplement L180–183
- 這檢查的是設計偏誤，不是逼真度。〔推論〕

**作者自己承認的缺口**
- 原句：「A key opportunity for simulator improvement is improved modeling of … ongoing branching evolution in terminal (leaf) subclones, spatial effects and mutation calling error characteristics … Single-cell WGS may help build benchmarking datasets complementary to simulations, using pseudo-bulk as the ground truth」。〔論文〕T21 L205
- 同段也提到 long read 的 mutation-to-mutation 與 mutation-to-SNP phasing 是未來機會。〔論文〕L205

**neutral tail 敏感度**
- 用 Tarabichi 2018 的 branching process，在 4 顆 titration 腫瘤上加入 tail 突變，看方法排名和分數的變化。〔論文〕L353–360
- 突變率 5–50 / cell / division，原句：「aimed to cover a realistic but high range」。沒有和真實 VAF 分布比。〔論文〕同上
- 這是穩健性檢查，不是逼真度。〔推論〕

**依據資料：** PCAWG＋文獻，涵蓋乳、前列腺、肺、大腸、白血病、胰、肉瘤、腎、腦、淋巴、頭頸、甲狀腺。GIAB GM24385 Illumina 300×。〔論文〕L211、L217

### 3.6 PhylogicSim500 與 SimClone1000（PCAWG，Dentro et al. 2021 Cell，PMC8054914）

**PhylogicSim500**
- 作者自稱：「we followed specific guidelines to ensure biologically realistic and heterogeneous data」。〔論文〕STAR Methods「Simulation of subclonally heterogeneous samples – PhylogicSim500」
- 實際規則：
  - subclone 數：線性從 {0–4} 抽，分支從 {2–4} 抽。
  - 每群 CCF 至少 0.1，且和最近一群相距 ≥0.1。
  - SNV 數 U[2000, 7000]。
  - CN 取自 853 個 PCAWG 樣本的 ABSOLUTE 結果。
  〔論文〕同上
- 只有 CN 來自真實資料。樹形和 clone 數是固定集合。〔推論〕

**SimClone1000**
- 原句：「The values for the grid parameters were taken to cover the range of values seen in the 2,778 samples from PCAWG and beyond」。〔論文〕STAR Methods
- grid 的來源：
  - coverage 固定 48.47×，是 PCAWG 平均。
  - purity 用 PCAWG 的值做 kmeans，分 6 群。
  - 克隆突變數 5 群，其中一群固定 10⁵，代表 hypermutator。
  - clonal 比例 5 群，其中一群固定 0.995，代表 melanoma。
  - subclone 數 {0,1,2,3+}。
  〔論文〕同上
- 另外在多層加入雜訊，避免方法反推 grid。〔論文〕同上
- 這是「覆蓋真實範圍」，不是「符合真實分布」。〔推論〕

**方法行為的並排比較**
- Fig. 1D 是方法間相似度熱圖。原句：「The upper triangle shows the similarities on the 2,658 PCAWG samples and the lower triangle on a validation set of 965 simulated samples」。〔論文〕Fig. 1D 圖說
- 這是本次找到最直接的「真實 vs 模擬」方法行為並排圖。但它看的是方法彼此的相似度，不是資料本身。〔推論〕

**一個可用的真實樹形統計（非模擬器本身）**
- 用 read 層 phasing（同 read 上兩個 SNV 的 cis／trans 關係）估計 branching vs linear：兩個 subclone 是兄弟的機率是 parent–child 的 3.11 倍，95% CI [1.71, 7.50]。〔論文〕Results「Further characterization of ITH using mutation phasing」，Fig. 4D
- TRACERx 100 的同一比值是 2.86，95% CI [1.93, 5.07]。〔論文〕Fig. 4E
- 作者沒有拿這個比值去檢查 PhylogicSim500 或 SimClone1000 的樹。〔推論：在該文 `simulat` 關鍵字附近沒找到〕
- 這是少數能直接當「樹形逼真度」參考的真實統計。來源是短讀長；long read 的 phasing 能讓它更有力。〔推論〕

**依據資料：** PCAWG 泛癌，Illumina WGS。

### 3.7 PhyloWGS（Deshwar 2015 Genome Biol，PMC4359439）

**模擬**
- φ 值手寫在 Table 3，例如 3 群時是 0.44、0.11。
- 原句：「a_k ∼ Binomial(d_k, 1 − φ_u + 0.5φ_u); d_k ∼ Poisson(r)」。〔論文〕「Applying PhyloWGS to simulated data」
- 沒有逼真度論述。〔論文：在 `realistic|real data` 關鍵字內只找到批評其他方法「unrealistic assumption」的句子〕

**真實 read 資料（重建能力，不是逼真度）**
- TCGA benchmark 4：正常細胞＋HCC1143 細胞株＋spike-in 子代，依已知比例混合，30×。〔論文〕「TCGA benchmark」
- 這是「已知比例的真實 read 混合」，真值是比例，不是演化樹。〔推論〕

**依據資料：** 乳癌細胞株 HCC1143，CLL077，Illumina。

### 3.8 Canopy（Jiang 2016 PNAS）

- 手寫固定樹與 P，加 N(0, 0.01) 擾動。〔前次調查〕A_bulk §8（PMC 全文本次下載失敗，未重核）
- 真實端：MDA-MB-231 的單細胞衍生株，確認推論的 clone 存在。〔前次調查〕
- 這是重建能力的真實驗證，不是模擬逼真度。〔推論〕
- 依據：乳癌細胞株與 xenograft，Illumina。

### 3.9 LICHeE（Popic 2015 Genome Biol，PMC4501097）

**模擬的設計依據**
- 原句：「in accordance with the branched-tree cancer evolution model」。參數 P_SSNV=0.15、P_CNV ∈ {0, 0.1, 0.18}、P_Death=0.06，迭代 50 次，100 棵樹，「several hundred to thousands of nodes」。〔論文〕「Simulations」
- localized sampling，原句：「is meant to mimic biopsies from spatially distinct sites」。〔論文〕同上
- 參數值沒寫出處。〔論文：同段〕

**和真實比較**
- 樹的比較只有真實資料重建 vs 已發表樹：ccRCC 8 人中 5 人拓樸相同；另有 HGSC；乳癌 xenograft 和單細胞一致。〔論文〕Results
- 模擬樹本身沒和真實比。〔論文〕

**依據資料：** ccRCC、HGSC、乳癌，多區域深定序，Illumina。

### 3.10 CALDER（Myers 2019 Cell Syst）

- 改寫 El-Kebir 2018 的 agent-based branching 模擬：每次複製得新突變的機率 0.2，driver 機率 0.001，fitness 0.02，到 10⁷ 細胞開始取樣，Poisson(200) 深度。〔前次調查〕A_bulk §6
- 逼真度比較：前次調查沒記錄。本次 Europe PMC 全文 XML 取得失敗，在可讀來源內沒查證。
- 真實資料：CLL，無真值。〔前次調查〕

### 3.11 CITUP（Malikic 2015 Bioinformatics）

- 只讀過摘要。
- 程式：從預先列舉的拓樸隨機挑一棵；頻率加高斯誤差 σ=0.10；沒有 read。〔前次調查〕A_bulk §10，`src/generatingFrequencies.cpp`
- 逼真度：未知，論文未讀。

### 3.12 SPRUCE（El-Kebir 2016 Cell Syst）

- 20 棵手設多狀態完美演化樹。〔前次調查〕A_bulk §11
- 在本機全文以 `realistic` 搜尋，沒找到逼真度論述。〔論文：`M09_spruce_2016/fulltext.md`〕
- 真實資料：CLL077、前列腺 A22。〔論文〕L652

### 3.13 Sapling（Qi & El-Kebir，WABI 2024；AMB 2026）

- 原句：「randomly generating an unrooted, node-labeled tree T with n nodes/mutations using Prüfer sequences … root the tree T uniformly at random … Dirichlet … Poisson distribution with mean λ = 100 … binomial」。〔論文〕M10 fulltext L475–483（WABI §4.1）
- Prüfer 均勻樹沒有生物依據，作者也沒說要像真實。〔推論〕
- 真實資料：TRACERx 100 肺癌，用原作者的 cluster，看解空間摘要。這是應用，不是逼真度。〔論文〕L2350

### 3.14 MyClone（Guo 2025 BMC Bioinformatics，PMC12506407）

**targeted 模擬（cfdna-wgs 框架）**
- 原句：「this simulated data mimicked a family of phylogenetically related cancer cell populations … so that copy number changes affected the mutant allele counts realistically」。〔論文〕M11 L63
- 「The parameter settings for this dataset referred to the characteristics of deep-targeted sequencing data in clinical settings [43]」。只是參考設定，沒有比較。〔論文〕L65
- 生成規則：
  - cancer fraction U(0.3, 0.8)。
  - 隨機樹。
  - SNV:CNA = 199:1。
  - 計數 Binomial。
  〔論文〕L225–228

**bulk 模擬（TRACERx 工具）**
- 原句：「leverages detailed statistical distributions from the TRACERx 421 cohort to ensure simulations reflect real-world genomic characteristics」。〔論文〕L79
- 這是轉述工具的設計意圖，沒有自己驗證。〔推論〕
- 深度改成 2,000／200／60，不再是 TRACERx 的值。〔論文〕L79、L91

**真實資料（重建能力）**
- 乳癌 xenograft 7 例。和 PyClone 比 clone 數；SA494 用單細胞資料核對 Clone 1 的成員。〔論文〕L107–121

**依據資料：** 臨床 targeted（乳癌 ctDNA）、TRACERx（肺癌），短讀長。

### 3.15 PhyClone 2025 的自製模擬（FS-CRP、TSSB）

- 原句：「Tree topologies and clusterings were simulated using the FS-CRP prior … the tree-structured stick breaking (TSSB) prior … diploid heterozygous mutations with a tumour content of 1.0」。另有「cellular prevalence drawn from a Uniform distribution」。〔論文〕M01 fulltext L198、L273–324
- 用方法自己的 prior 抽樹，對自家方法有利。作者沒討論逼真度。〔推論〕
- 本機鑑識：TSSB 資料 root 是最大群的只有約 62–76%。〔前次調查〕`notes/05_OTHER_SIMULATORS.md`「TSSB」
- 真實資料：HGSOC 3 病人，參考樹來自單細胞＋bulk＋targeted（McPherson 2016）。〔前次調查〕A_bulk §1

### 3.16 參考：會產生真值、也比過真實 VAF 的演化動力學模擬

這些不是建樹論文附帶的模擬器，只當做法參考。詳細內容見 A_sim §1.19–1.21。

- Williams 2018：ABC＋後驗預測 VAF 直方圖，和真實 WES／WGS 比。
- MOBSTER／TEMULATOR：真實 PCAWG 的 VAF 尾巴，加上 dN/dS 作為正交證據。
- CHESS：ABC-SMC，Wasserstein 距離，只在合成資料上驗證。

這類比較只到 VAF 分布，不到樹。〔前次調查〕

## 4. 跨模擬器的共同做法與共同缺口

### 共同做法〔推論，依第 3 節〕

1. **參數或樹從真實隊列取，輸出不比。**
   - 例子：TRACERx 工具、PhylogicSim500、SimClone1000、SMC-Het 2025。
   - 「像真的」的論據是輸入的出處。
2. **用真實 read 當底，繼承 read 層真實性。**
   - 例子：SMC-Het 用 GIAB trio，PhyloWGS 用 TCGA benchmark 4 的混合。
   - 只到 read 層，不涵蓋演化。
3. **比模擬值和設計值。**
   - 例子：SMC-Het 2020 的 Fig. 4。
   - 檢查的是模擬器有沒有照設計做，不是設計對不對。
4. **在真實資料上比方法行為。**
   - 例子：SMC-Het 2020 的 PD4120；PCAWG 的 Fig. 1D。
   - 間接證據：benchmark 結論可能轉移到真實資料。
5. **在真實資料上做重建能力驗證，和模擬分開。**
   - 例子：Pairtree、Orchard（B-ALL 專家樹）；LICHeE、Canopy、MyClone（單細胞）；PhyClone（HGSOC）。
   - 不回答逼真度。

### 共同缺口〔推論〕

1. **樹形分布沒人比。** branching／linear 比例、clone 數、truncal 比例、枝長分布、clone 比例分布，都沒有和真實隊列做雙樣本比較。
   - SMC-Het 2025 刻意平衡 branching 和 linear。
   - TRACERx 工具的 n_nodes 不用真實 NClusters。
2. **「差多少算一樣」沒定義。** 唯一有數字的是 SMC-Het 2020 的「方向一致」（GLM），而且有一個反例（MutationSeq）沒有解釋。
3. **參數之間的相關被打散。** TRACERx 工具多數欄位獨立抽；PhylogicSim500 的 CN 來自 PCAWG，其他參數獨立。
4. **單一 bulk 的 VAF 分布形狀沒和真實比。** 例如 overdispersion、neutral tail。SMC-Het 2025 只做敏感度，作者自己列為改進方向。
5. **依據全部是短讀長。** 沒有 HP、phasing 層的逼真度證據。
   - PCAWG 用 read phasing 得到的 branching／linear 比值（3.11）是現成的真實統計，但沒被拿去檢查模擬器。
6. **癌種集中。** 肺（TRACERx）、PCAWG 泛癌、B-ALL、乳癌。只用其中一組調模擬器，就會有 R6 提到的「只適用單一癌種」風險。

### 對本週第 3 項的可能借用〔推論，不是選擇〕

- **用 PCAWG 的 branching／linear 比值當樹形參考值。**
  - 比較對象：新舊模擬器的真值樹。
  - 能檢查：樹形比例是否落在真實的信賴區間內。
  - 不能檢查：資料層。這個比值本身也來自重建結果，不是真值。
- **照 SMC-Het 2020 的「方法行為一致性」設計：**
  - 新舊模擬資料和真實 long-read 資料（HG008、COLO829、HCC1395）跑同一組重建方法。
  - 看效應方向是否一致，例如深度效應、方法排名。
  - 它只能說 benchmark 結論可能轉移，不能說模擬像真實。
- **照 PCAWG Fig. 1D 並排方法相似度矩陣：** 一邊用真實樣本，一邊用模擬樣本。這需要多個真實樣本，三株細胞可能不夠。

## 5. 未決問題

1. **Pairtree SI** 怎麼定義「realistic, diverse, and resolvable」（Supp Fig S18–S21）：沒讀。
2. **SMC-Het 2015／2020 被引用的「validated」細節：**
   - 2015 BAMSurgeon 的 FP trinucleotide profile「very similar to one found in human tumors」。〔前次調查〕A_sim §1.5
   - 2020 的 Supplementary Figure 3 沒讀。
3. **CONIPHER Nature Protocols 的 Supplementary Methods 4：** 沒讀，不知道有沒有輸出比較。
4. **Zenodo 資料用的是哪張摘要表：** 2022 年產生 Zenodo 資料時，用的是隨機表還是真實表，無法確認。
5. **CALDER、Canopy 全文：** 本次 Europe PMC 取得失敗，靠前次調查；CITUP 只讀過摘要。
6. **MyClone 的 cfdna-wgs 框架（文獻 [39]）：** 原始出處沒定位。
7. **PCAWG 的 3.11 能否直接比：** 它和 TRACERx 的 2.86 能否當模擬器樹形的參考值，要先確認它的條件（haploid 區域、powered pairs）和單一 bulk 模擬的樹是否可比。
8. **本文查過的範圍：**
   - 本機全文：T21／M07（含 supplement）、T22、M01、M10、M11、M12、M09。
   - Europe PMC 全文：PMC9780082（Pairtree）、PMC4359439（PhyloWGS）、PMC4501097（LICHeE）、PMC8054914（PCAWG ITH）。
   - 程式：`TRACERx_simulation_tool@facd2d7`、`pearsim@f22db48`。
   - 其他來源沒查。
