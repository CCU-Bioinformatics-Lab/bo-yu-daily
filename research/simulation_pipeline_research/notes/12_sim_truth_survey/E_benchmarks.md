# E 組：跨方法 benchmark 與 read 層模擬框架——輸出哪些真值、被哪個指標用到

調查日期：2026-11-20。調查者：subagent（E 組）。本檔只描述現有 benchmark，不提議 diplosim 怎麼改。

研究問題：腫瘤演化樹重建的 benchmark／比較研究，用模擬器產生了哪些資訊（真值與觀測）來驗證各方法重建的樹？每項真值被哪個指標用到？模擬資料有沒有和真實資料比過？

標記：〔論文：位置〕〔程式：檔案:行號@commit〕〔本機筆記：路徑〕〔推論〕。「只讀摘要」會明寫。下載的原始檔、程式都放在 scratchpad `sim_truth_survey/dl_bench/`，沒有放進 repo。

已有本機分析（不重做機制，只補真值與指標）：`research/simulation_pipeline_research/notes/09_HOW_SIMULATORS_ARE_BUILT.md`（以下簡稱「09」）、`11_SIMULATOR_EVOLUTION_ASSUMPTIONS.md`（「11」）、`05_OTHER_SIMULATORS.md`（「05」）、`research/literature/papers/M07_smchet_benchmark_2024/`（「M07」）。

---

## 0. 總表

「真實性檢查」＝作者有沒有拿模擬資料（或模擬器輸出的統計量）和真實腫瘤資料比。「方法在真實資料上的表現」不算模擬器真實性檢查，表中分開寫。

| 名稱 | 真值項目 | 觀測（給方法的輸入） | 指標（用哪個真值） | 真實性檢查 | 證據層級 |
|---|---|---|---|---|---|
| SMC-Het DREAM（Salcedo 2020 框架＋2024 benchmark） | 設計樹（node、parent）、每個 node 的 CP、SNV→node、CN 事件（整條染色體、在哪個 phase）、purity；phase a／b 的 read pool | tumor／normal BAM（Illumina short read）→ MuTect VCF（ref／alt）、Battenberg CN 與 purity | 1A purity；1B clone 數；1C 每群 CP×SNV 數的 EMD；2A／2B co-clustering 矩陣（AUPR＋AJSD）；3A／3B CCM＋ADM＋ADMᵀ＋cousin 四矩陣的 Pearson | **部分**：(a) 模擬值對設計值（trinucleotide、CCF、logR、BAF），不是對真實腫瘤；(b) 和一個真實腫瘤 PD4120（188×）並排跑，比「深度—分數趨勢」與「方法排名」是否一致；(c) 2024 比 PCAWG 來源與非 PCAWG 來源腫瘤的平均分數（0.893 vs 0.889）。**沒有定義「差多少算像」** | 論文全文＋評分程式 |
| Miura et al. 2020（ClonePhyTester） | clone genotype（0／1 矩陣，`.meg`）、clone tree（`.nwk`）、clone 在 sample 的頻率、MA 的 migration | 多 sample 的 ref／alt 計數（`_readcount.txt`） | MLTED（突變樹編輯距離）、突變對順序錯誤率（concurrent／sequential／parallel）、TreeVec、RF | **沒有**：只有 G7／G12 樹形抄自兩位病人；另用一個真實資料集（A7）看方法結果是否「一致」 | 論文全文＋repo 檔案列表 |
| Pairtree benchmark（Wintersinger 2022） | parent 向量、φ（clone 在每個 sample 的頻率）、η、SNV→cluster | `.ssm`：var／total reads（ω 固定 0.5） | VAF reconstruction loss（相對真值 φ 的 log-likelihood 差，bits）；relationship error（與「所有和真值 φ 相容的樹」的 pairwise 關係分布比 JSD） | **沒有**：只描述模擬樹自己的性質（Supp Fig S18–S21）。真實 14 例 B-ALL 只用來比方法對專家樹 | 論文全文＋本機 `pairtree@13e33dd` 程式 |
| Single-cell：SCITE（Jahn 2016）為代表 | 突變樹、每個 cell 掛在哪個 node、完美 0／1 矩陣 | 加 FP、FN、missing 的 0／1 矩陣 | 「parent 錯的 node 數」；FN rate 估計值對真值的相關 | **間接**：錯誤率、missing 比例的範圍取自真實資料估計值（FN 0.10–0.43、missing 22–58%），沒有比資料分布 | 論文全文 |
| CellCoal（Posada 2020；v2.x） | cell genealogy（Newick）、分支時間、每個 cell 的 maternal／paternal 真實 haplotype、祖先序列、每個 site 在哪條 copy 突變幾次 | 每 cell 的 read 計數、genotype likelihood、VCF；v2 另有 pooled bulk 計數 | 論文本身只示範「ML genotype 對真值 genotype 的錯誤率」；repo 附 CellPhy＋RF 距離範例 | **沒有**（主文）。只有內部檢查：觀測到的 ADO、錯誤率、doublet 等和設定值相符 | 論文全文＋repo 程式 |
| HeteroGenesis＋w-Wessim（Tanner 2019）與其 benchmark（Tanner 2021） | 每個 clone 的變異清單與發生順序、每條 copy 的 FASTA、phased CN、bulk VCF（AF、CN、PH＝A／B copy）、真值 CCF | 每個 clone 的 exome read（BAM，Illumina 型）；benchmark 用 Mutect2 等呼叫 | 2021：caller 的 precision／recall／F1；purity、ploidy 誤差；CN heatmap；CCF 的 MADif（逐 SNV 平均絕對差）；ARI。**沒有評估樹** | **只在 read 層**：on／near target 比例 79.7%（真實 75.8%）、mode coverage 28×（真實 8–29×）；沒有比演化或 VAF 分布 | 論文全文（兩篇） |
| MACHINA `simulate`（El-Kebir 2018） | clone tree、vertex 的 site 標籤、migration graph、clustering、drivers | 每個 sample 的 ref／alt 計數（200×、purity 1） | modified RF（clone tree）；migration graph 的相似度；seeding 突變的 precision／recall | **沒有** | 論文全文＋09 §4.5 程式 |
| tumopp（Iwasaki & Innan 2017） | 每顆細胞的祖先 id、座標、出生時間 | 本身不產生 read（Miura 2020 自己加 Poisson＋Binomial 計數） | 由使用者定 | 本次沒查 | 只讀 README |
| Lai et al. 2024「Evaluation of simulation methods for tumor subclonal reconstruction」（arXiv 2402.09599） | 不產生資料；回顧 51 個模擬方法 | — | — | **沒有定量比較**：只逐項列功能（變異類型、樹模型、modality、可重現性） | 預印本全文 |
| CHESS、TNSim | 已在 09 §7、11 分析 | — | — | — | 本機筆記 |
| OncoLib、Tumorsim、Sc-Sim、SimClone | 見 §10「沒找到」 | | | | |

---

## 1. SMC-Het DREAM Challenge

### 1.1 名稱、版本、評估對象

- 框架論文：Salcedo et al. 2020, *Nat Biotechnol* 38:97–107, doi:10.1038/s41587-019-0364-z（PMC6956735）。benchmark 論文：Salcedo, Tarabichi et al. 2024/2025, *Nat Biotechnol* 43:581–592, doi:10.1038/s41587-024-02250-y（本機 M07）。
- 模擬程式：CPAN `BOUTROSLB/NGS-Tools-BAMSurgeon-v1.0.0`（Perl），BAMSurgeon tag 1.2＝`30901c2`〔11 §版本〕。評分程式：`uclahs-cds/tool-SMCHet-scoring` commit `fa67302`（Python 2.7）〔程式〕。
- 評估對象：31 個方法、51 個腫瘤、12,061 次執行；加 5 個參考方法（random、PCAWG brute-force、one-cluster、DPClust、PhyloWGS）〔M07 summary §一句話定位、§執行限制〕。只有 7 個方法交 sc3（樹）〔論文 2024 Results，`pmc_fulltext.txt:199`〕。

### 1.2 樹怎麼產生、規模

- 51 棵人工設計樹：25 棵依 PCAWG 人工建樹、16 棵依文獻、10 棵依 PD4120 做邊界案例〔論文 2024 Methods，`pmc_fulltext.txt:273`〕。
- 從真實腫瘤只取 5 類參數：purity；subclone 數、CCF、branching／linear；clonal／subclonal CNA 數；每個 subclone 的 SNV 數；trinucleotide signature 比例〔論文 2024 Supplementary Note 2，`supplement.txt`〕。
- 規模分布見 2024 Fig. 1b（subclone 數、WGD、linear vs branching、NRPCC、SNV 總數、subclonal SNV 比例）〔論文 2024 Fig. 1 圖說〕。有兩個 >100,000 SNV 的腫瘤〔M07〕。另有 5 個腫瘤的 titration（8×–128×）〔M07〕。
- 有 CN：整條染色體 gain／loss、WGD〔論文 2020 Results "Whole arm and whole genome copy number changes"〕。只有一個 bulk sample。
- **有 read 層**：GIAB GM24385（HG002）300× Illumina BAM → PhaseTools 定相 → 依 phase × 染色體切成 sub-BAM → 依 CP 與 fractional copy 下採樣 → BAMSurgeon spike-in → 合併〔論文 2024 Methods `pmc_fulltext.txt:279`；2020 Methods "Splitting BAM reads"〕。

### 1.3 輸出的真值

| 真值 | 來源／檔案 | 證據 |
|---|---|---|
| 設計樹（node、parent、每個 node 的 `percent`） | 設計 YAML；評分前由 `gentruth.py` 轉成 `<prefix>.truth.3A.txt`（每行 `node<TAB>parent`，0＝normal） | 〔程式 `smc_het_eval/gentruth.py:69-80, 142-153@fa67302`〕 |
| SNV→node | 每個 node、每條染色體、每種變異的真值 VCF：`<prefix>chr{1..22,X,Y}{_cN...}_cK_{snv,sv,indel}.vcf`；轉成 `.truth.2A.txt`（每行一個 SNV 的 node 編號） | 〔程式 `gentruth.py:26-39, 103-108`〕 |
| purity | `.truth.1A.txt`＝root 直接子 node 的 φ 加總 | 〔程式 `gentruth.py:10-16`〕 |
| clone 數 | `.truth.1B.txt`＝有突變的 node 數 | 〔程式 `gentruth.py:18-24`〕 |
| 每群 CP 與 SNV 數 | `.truth.1C.txt`（`群號<TAB>SNV數<TAB>φ`；false positive 另成一群 φ＝0） | 〔程式 `gentruth.py:162-171`〕 |
| co-clustering 矩陣 CCM | `.truth.2B.gz`（n×n） | 〔程式 `gentruth.py:62-67`〕 |
| ancestor–descendant 矩陣 ADM | `.truth.3B.gz`（n×n） | 〔程式 `gentruth.py:83-90`〕 |
| CN 事件、phase | 設計 YAML 與 read pool；評分檔案**不含** | 〔推論：`gentruth.py` 沒有讀 CN 或 phase〕；CN 真值在論文分析裡用到（"True CNA status was called on the basis of the known truth"〔論文 2024 Methods `pmc_fulltext.txt:335`〕） |
| 公開位置 | Synapse syn2813581（"SNV, SV, CNA and indel calls and corresponding truth files"；要登入）；BAM 在 EGA EGAS00001002092 | 〔論文 2024 Data availability `pmc_fulltext.txt:433`〕。Synapse 實際檔名本次沒登入確認 |

注意：`gentruth.py` 把真值限制在「傳入 VCF 中出現的突變」（`get_node_muts`，`gentruth.py:155-160`）。2024 論文說評分用的是包含所有 spike-in 的 perfect SNV call〔論文 `pmc_fulltext.txt:299`〕。兩者一致的條件是傳入的 VCF 就是 perfect call〔推論〕。

### 1.4 觀測輸出

- 參賽者拿到：MuTect VCF（ref／alt）、Battenberg 的 allele-specific CN segment（含 subclonal 兩狀態）與 purity／ploidy；排除 X、Y〔M07 summary §參賽者拿到的輸入〕。

### 1.5 評估指標（精確定義與用到的真值）

| subchallenge | 定義 | 用到的真值 | 證據 |
|---|---|---|---|
| 1A purity | `1 − |ρ − c|`（程式另有 `sqr` 選項） | purity | 〔論文 2024 `pmc_fulltext.txt:285`；程式 `SMCScoring.py:78-84`〕 |
| 1B clone 數 | `(L + 1 − min(L+1, |κ−L|)) / (L+1)` | clone 數 | 〔論文；程式 `SMCScoring.py:105-111`〕 |
| 1C CP 分布 | `1 − EMD`：把每個 SNV 依所屬群展開成 CP 向量，排序後算平均 |φ_pred − φ_true|（normalized earth mover's distance）；程式取原版與 scaled 版 | 每群 CP、每群 SNV 數 | 〔論文 2020 "Sub-challenge 1C Metric"；程式 `SMCScoring.py:171-220`〕 |
| 2A／2B 分群 | (AUPR＋AJSD)/2；兩者都先用「全部一群」與「每個 SNV 一群」兩個最差解正規化到 0–1。AUPR：把 CCM 每個 entry 當二元分類分數；AJSD：CCM 每列當機率分布，對真值列算 JSD 再平均（ε＝0.01） | CCM（由 SNV→node 產生） | 〔論文 2020 Methods "SC2"；論文 2024 `pmc_fulltext.txt:285`〕 |
| 3A／3B 樹 | 把 CCM、ADM、ADMᵀ、cousin＝1−CCM−ADM−ADMᵀ 橫向接成 n×4n 矩陣，算預測與真值的 Pearson；再以 one-cluster 與 n-cluster 兩個最差解正規化：`((s − worst)/(1 − worst) + 1)/2`，負值歸零 | CCM＋ADM（由 SNV→node＋parent 產生） | 〔論文 2020 Methods "SC3"；程式 `SMCScoring.py:978-1036`〕 |

- false negative 加成一群 CP＝0、從 normal 長出；false positive 評分前移除〔論文 2024 `pmc_fulltext.txt:299`〕。
- 每個 {tumor, subchallenge} 內 min–max 正規化〔同上〕。所以排名用的是相對分數〔M07 推論〕。
- 指標選擇有實驗依據：9 位專家對 30 種樹形的錯誤情境排序，共 2,088 筆；比較候選指標和專家排序的一致性；SC3 選 Pearson「because it allows for assessment with a non-binary truth」〔論文 2020 Results 第 2 段〕。
- **是否比完整樹正確：否。** sc3 是 SNV 對層級的關係矩陣相關係數。2024 另在 Supp Fig 2 分析「每個 SNV 的 parent 是否推對」、branching 辨認、合併／拆分 node〔論文 2024 `pmc_fulltext.txt:199`〕；沒有「整棵樹完全正確」的比例〔在 2024 主文與 Methods、關鍵字 exact／identical topology 內沒找到〕。

### 1.6 模擬資料像不像真實資料

1. **模擬值對設計值**（2020）："Each of the simulated features was verified by comparing simulated to designed values … trinucleotide context, cancer cell fraction and copy number segment logR ratios and B-allele frequencies"〔論文 2020 Results 段末〕。這是內部一致性，不是和真實腫瘤比。
2. **和真實腫瘤並排**（2020）：真實腫瘤 PD4120（188×，有高品質共識重建當金標準）和 5 個模擬腫瘤一起做 8×–128× titration、4 種 SNV caller、2 種重建方法〔論文 2020 "General features"〕。比的是**下游結論是否一致**：
   - SC2A「effective read-depth 每加倍，分數約 +0.1」在模擬與真實腫瘤都看到；60× 以上趨平〔同上〕。
   - DPClust 在 SC1 勝 PhyloWGS、PhyloWGS 在 SC2 勝 DPClust，在真實高深度腫瘤也重現（"Validating these results"）〔同上〕。
   - 不一致處：MutationSeq 在真實腫瘤上的表現比在模擬腫瘤好很多〔同上〕。這表示模擬的 read 錯誤型態和真實資料不同〔推論〕。
   - 只有 1 個真實腫瘤；沒有定義「差多少算一致」，只看效應方向與統計顯著性〔推論，依原文〕。
3. **設計來源偏差**（2024 Supp Note 2）：PCAWG 來源 25 個腫瘤 sc1A 平均 0.893，非 PCAWG 16 個 0.889；作者據此說設計方式沒有影響分數〔論文 2024 Supplementary Note 2〕。這檢查的是循環論證，不是資料的真實性。
4. 作者自己在 Discussion 列缺口：要改善 leaf subclone 持續 branching、空間效應、caller 錯誤特徵；"Benchmarks on realistic datasets are needed"〔論文 2024 `pmc_fulltext.txt:267`〕。
5. **沒做**：在 2020、2024 正文與 Methods、關鍵字 real／realistic／compar 內，沒找到「模擬 BAM 的 VAF 分布、depth 分布、clone 數分布 vs 真實腫瘤」的定量比較或門檻。

### 1.7 haplotype／phase 真值

- 有，但只在模擬內部：每個突變 spike-in 到特定 phase 的 read pool〔論文 2020 "Phasing of mutations"〕；phase a／b 每個 node、每條染色體各一半〔程式 CPAN `bin/make_yaml_het.pl:240-244`，引自 11〕。
- phase 不是整條染色體一致：PhaseTools phase set 中位約 85 kb，接不上的 block 隨機旋轉〔論文 2020 Methods "Phasing"〕。
- 評分真值檔不含 phase〔程式 `gentruth.py` 全檔沒有 phase 欄〕。作者把 long read 的 mutation-to-mutation／mutation-to-SNP phasing 列為未來方向〔論文 2024 `pmc_fulltext.txt:267`〕。

---

## 2. Miura et al.（2018／2020）clone phylogeny 方法比較

### 2.1 名稱、版本、評估對象

- Miura S, Vu T, Deng J, Buturla T, Choi J, Kumar S. Power and pitfalls of computational methods for inferring clone phylogenies and mutation orders from bulk sequencing data. *Sci Rep* 2020;10:3498. doi:10.1038/s41598-020-59006-2（PMC7044161）。
- 程式與資料：`SayakaMiura/ClonePhyTester` commit `4ed9843`（v0.1.1，2019-10-28）〔程式 README〕。
- 評估 7 個方法：CloneFinder、MACHINA、Treeomics、LICHeE、MixPhy、PhyloWGS、Cloe〔論文 Introduction〕。另測 GraPhyC 共識樹〔論文 Results〕。

### 2.2 樹怎麼產生、規模

- 330 份資料，每份 6–11 個 sample〔論文 Results 第 1 段〕。
- G7、G12（60 份）：樹形抄自兩位病人 EV005、RK26 報告的樹；7 或 12 個 clone；34–89 個 SNV；資料取自 CloneFinder 論文〔論文 Methods "G7 and G12"〕。
- P10（30 份）：10 棵 birth–death 隨機樹；sample 內有 2–6 個祖先 clone 持續存在〔論文 Methods "P10"〕。
- MA（60 份）：取自 MACHINA 網站；primary＋4 或 7 個 metastasis；polyclonal seeding；另有 50× 版本（MA50）〔論文 Methods "MA"；README〕。
- TG：tumopp 3D 生長（hexagonal lattice，10,000 顆細胞，linear／step／constant 三種分裂模型），purity 1（tumopp 不模擬正常細胞）〔論文 Methods "TG"〕。
- read 計數：期望 VAF＝帶突變 clone 頻率和 ÷ 2；depth ~ Poisson(100)；alt ~ Binomial〔論文 Methods〕。MA 是 200×〔論文 Results "Impact of low sequencing depth"〕。
- CN：G7-CNA 每條染色體分 paternal／maternal，SNV 放在其中一條，加 gain、loss、LOH，期望 VAF 與 depth 依 CN 調整〔論文 Methods G7-CNA 段〕。其餘無 CN。**沒有 read 層（BAM）**。

### 2.3 真值

| 真值 | 檔名 | 證據 |
|---|---|---|
| 真值 clone genotype（`A`＝wild、`T`＝mutant，SNV 順序和計數檔相同） | `G7/True/G7-N.meg`（100 份） | 〔程式 repo 檔案列表＠4ed9843；README "Simulated datasets"〕 |
| 真值 clone tree | `G7/True/G7-N.nwk`（30 份）；`MA/True/MA-*.nwk` | 〔程式 檔案列表〕 |
| MA 的 migration、去重複 genotype | `MA/True/*_Mig.txt`、`*_True_NoRedun.meg` | 〔程式 檔案列表〕 |
| 各方法推論結果 | `<dataset>/Inferred/<method>/*.meg`、`.nwk`、`_TrueCloneAnnotation.txt` | 〔程式 檔案列表〕 |

clone 頻率、paternal／maternal 標記：在 repo 檔名中沒找到獨立的真值檔（`G7cna/G7CNV<N>CF.txt` 的內容本次沒打開）〔程式 檔案列表〕。

### 2.4 觀測

- `G7/G7-N_readcount.txt`：欄位 `SNVID Wild Mut R1:ref R1:alt …`（每個 sample 一對 ref／alt）〔程式 `G7/G7-1_readcount.txt` 前 5 行＠4ed9843〕。

### 2.5 指標

| 指標 | 定義 | 用到的真值 | 證據 |
|---|---|---|---|
| MLTED | multi-labeled tree edit distance：把 clone tree 看成突變樹（突變標在邊上）；推論樹沒放到的突變放在 root | 真值樹＋突變在哪條邊 | 〔論文 Methods "MLTED"〕 |
| 突變順序錯誤率 | 所有 SNV 對分成 concurrent（同一條邊）、sequential（祖先—後代）、parallel（不同分支）。每類：(真值對在推論中缺少的比例 ＋ 推論對錯誤的比例)/2 | 真值樹＋SNV→邊 | 〔論文 Methods "The error rate of ordering mutations"〕 |
| TreeVec | 先把推論 clone genotype 對到最相似的真值 clone，用 MEGA-CC parsimony 重建樹，再算 Kendall 的 tip-label TreeVec 距離 | 真值 clone genotype＋真值樹 | 〔論文 Methods "Advanced Tree vector"〕 |
| RF | Robinson–Foulds 距離（同樣先做 clone 對應） | 同上 | 〔論文 Results "Accuracy of predicting branching patterns"〕 |
| 祖先 clone 偵測率、polyclonal metastasis 正確比例 | 文字與圖中報告 | 真值 clone 組成 | 〔論文 Results "Impact of persisting ancestral clones"〕 |

- **是否比完整樹正確：** 用距離，不報「完全相同」比例〔論文 Methods 四個指標〕。

### 2.6 真實性檢查

- **沒有**：在論文全文、關鍵字 realistic／empirical／compar 內，沒找到模擬資料統計量對真實資料的比較。
- 有的只是：(a) G7／G12 樹形取自真實病人；(b) 真實資料集 A7（乳癌）上方法的表現「和模擬一致」，HGSOC 兩例看 CNA 影響〔論文 Results "Empirical data analysis"〕。後者是方法驗證，不是模擬器驗證〔推論〕。

### 2.7 haplotype／phase

- 只有 G7-CNA 在模擬時區分 paternal／maternal，用來決定 CN 對 VAF 的影響〔論文 Methods〕。真值檔中沒找到這個標記〔程式 檔案列表〕。指標都不用 phase。

---

## 3. Pairtree benchmark（Wintersinger, Kulman, Morris 2022）

### 3.1 名稱、版本、評估對象

- Wintersinger JA et al. Reconstructing complex cancer evolutionary histories from multiple bulk DNA samples using Pairtree. *Blood Cancer Discov* 2022;3:208–219. doi:10.1158/2643-3230.BCD-21-0092（PMC9780082）。
- 模擬器 `morrislab/pearsim`（576 份實際用 `0b9b249`）；評估程式在 `morrislab/pairtree/comparison/`（本機 submodule `13e33dd`）〔05；本機 `upstream/SOURCE.md`〕。
- 評估：Pairtree、CALDER、PASTRI、CITUP、LICHeE、PhyloWGS〔論文 Methods〕。PhyClone 2025 也用這 576 份〔05〕。

### 3.2 樹與規模

- 576 份：K∈{3,10,30,100} clone × S∈{1,3,10,30,100} sample（K≥30 時跳過 S<10）× T∈{50,200,1000} depth × 每群 SNV 數 {10,20,100} × 4 份；`--alpha 0.1`〔05；程式 `pairtree/simulator/make_simulated_data.sh`〕。
- 樹：0.75 機率接在前一個 node 下，偏線性〔09 §4.2〕。無 CN（ω 固定 0.5），無 read 層〔05〕。

### 3.3 真值

| 真值 | 檔案 | 證據 |
|---|---|---|
| parent 向量 `structure`、φ（clone×sample 頻率）、η（population 比例） | `.truth.pickle`（選用 `.truth.npz`） | 〔05 §輸出〕 |
| SNV→cluster | `.params.json` 的 `clusters` | 〔05〕 |

### 3.4 觀測

- `.ssm`：`var_reads`、`total_reads`、`var_read_prob`（固定 0.5）〔05〕。

### 3.5 指標

| 指標 | 定義 | 用到的真值 | 證據 |
|---|---|---|---|
| VAF reconstruction loss | 每個 SNV×sample：log Binom(var | total, ω·φ_method) 與用真值 φ 的同值相減；取平均、換成 bits。多棵樹時依方法給的 likelihood 加權平均。負值＝比真值更貼資料 | 真值 φ＋SNV→cluster（baseline 由 `make_baseline_mutdist_from_sims.py` 算） | 〔論文 Methods "Benchmarking Pairtree Performance"；程式 `comparison/mutphi.py:14-27`、`eval_mutphis.py:29-35@13e33dd`〕 |
| relationship reconstruction error | 每對 SNV 的關係分布（同群／祖先／後代／分支）；方法端由輸出樹的經驗分布得到；真值端是**枚舉所有和真值 φ 相容的樹**（`enum_true_trees.py`）的分布。對每對算 JSD（log2），再平均；0＝完全相同、1 bit＝完全不同 | 真值 φ（不是只有真值樹） | 〔論文 Methods；Fig. 3 圖說；程式 `eval_mutrels.py:85-98`〕 |
| 成功率 | 24 小時內有輸出、不崩潰 | — | 〔論文 Fig. 3A〕 |

- 設計重點：真值不是「一棵樹」，而是「真值 φ 下所有可行樹的集合」，因為資料可能支持不只一棵樹〔論文 Methods〕。
- **是否比完整樹正確：否**；用 pairwise 關係分布。

### 3.6 真實性檢查

- **沒有和真實資料比**。作者寫 "We designed the simulation process to generate realistic, diverse, and resolvable clone trees"，支持材料只描述模擬樹自己的性質：大樹多由少數 subpopulation 組成、頻率變小、跨 sample 變異變小（Supp Fig S18–S21）〔論文 Methods "Selecting Comparison Methods"〕。Supplementary 本次沒讀。
- clone 數上限 3／10／30 的理由來自真實資料經驗（WGS 50× 約 3 個、多 sample 約 10 個、B-ALL 約 30 個）〔同上〕。這是參數範圍依據，不是分布比較〔推論〕。
- 真實資料：14 例 B-ALL（13–90 個 sample，中位 depth 212），以專家樹的 MAP φ 當 baseline 算 VAF loss；Pairtree 在 12/14 例 loss 介於 0 與 −0.05 bits〔論文 Results "Pairtree Met or Exceeded Expert Baselines"〕。這是方法驗證。

### 3.7 haplotype／phase

- 無：ω 固定 0.5，沒有 allele／phase 欄〔05〕。

---

## 4. Single-cell benchmark（Jahn／SCITE 為代表；Salehi 未定位）

### 4.1 範圍說明

- 「Salehi」：在 PubMed 關鍵字 "Salehi" ＋ "benchmark" ＋ "single-cell phylogeny" 內，本次沒找到一篇 Salehi 為作者的 single-cell 樹重建 benchmark。Salehi et al. 2021（*Nature*，DLP+ time series fitness）是應用研究，不是方法比較〔推論；未讀全文〕。需要使用者確認指的是哪篇。
- 以下用 Jahn, Kuipers & Beerenwinkel 2016（SCITE）當代表。另列兩篇 single-cell 評估（只讀摘要）：Khan & Mallory 2023 cell clustering benchmark（PLoS Comput Biol, doi:10.1371/journal.pcbi.1010480：SCG、BnpC、SCClone、RobustClone、SCITE、SBMClone，自寫模擬器，指標為分群準確度、V-measure）；Mallory et al. 2020 CNA detection benchmark（doi:10.1371/journal.pcbi.1008012）。

### 4.2 SCITE（Jahn et al. 2016, *Genome Biol* 17:86, doi:10.1186/s13059-016-0936-x）

- 樹與規模：隨機 mutation tree，n＝20 或 40 個突變，cell 均勻掛到 node（最多 100–400 個 cell）；每種設定 100–2000 棵〔論文 "Systematic evaluation of SCITE on simulated data"〕。
- 觀測：完美 0／1 矩陣加 FN（α 5–25%）、FP（β 10⁻⁵ 等級）、missing（1–60%）；錯誤率乘 lognormal 製造約 10% 的參數誤設〔同上〕。沒有 CN、read 層。
- 真值：mutation tree、cell attachment、完美矩陣〔同上〕。
- 指標：「how often a node has the wrong parent」；ML 樹在不可辨識區取最接近真值的排列；2 代表相鄰兩突變對調〔同上〕。錯誤率學習：MAP 估計 vs 真值 β 的相關〔同上 "Learning the error rates"〕。
- 是否比完整樹正確：parent 錯誤數＝0 時就是完全正確；論文以距離報告。
- 真實性檢查：**間接**。真實資料估計值：FN 0.43／missing 45%（JAK2 等）、FN 0.16／missing 22%、ADO 9.7%〔論文 real data 段〕；模擬的 FN 與 missing 範圍涵蓋這些值。沒有比資料分布〔推論〕。
- phase：無（二元）。

---

## 5. CellCoal（Posada 2020）

### 5.1 名稱、版本、用途

- Posada D. CellCoal: coalescent simulation of single-cell sequencing samples. *Mol Biol Evol* 2020;37:1535–1542. doi:10.1093/molbev/msaa025（PMC7182211）。論文描述 v1。
- repo `dapogon/cellcoal` HEAD `9edd973`（v2.2.x）。README 註明 v2 系列由 Claude Code 與作者共同開發〔程式 `README.md:11@9edd973`〕。
- 用於：CellPhy（Kozlov et al. 2022）的 benchmark；Lai 2024 回顧指出 42 個方法中只有 FastClone（用 DREAM 資料）與 CellPhy（用 CellCoal）用了通用模擬器〔預印本 arXiv 2402.09599 "Custom simulation methods predominate"〕。

### 5.2 樹與規模

- 中性 coalescent cell genealogy（指數成長、可多階段 demography），加 root branch 與 outgroup（normal）分支；可用使用者給的樹〔論文 "Coalescent Genealogy"〕。
- 樹是**細胞樹**，不是 clone tree；沒有 CN、SV；有 SNV、cnLOH、單點 deletion；ISM 或 finite-site；可用 30 種 signature〔論文 "Somatic Genotype Evolution"〕。
- 論文範例：100 cells × 100 sites，100 個突變〔論文 Example〕。
- read 層：**只模擬 read 計數，不產生 read**（README：「CellCoal simulates read counts, not individual reads」）〔程式 README 2.2.5 說明〕。

### 5.3 真值與檔名

| 真值 | 目錄／檔名 | 證據 |
|---|---|---|
| cell genealogy（Newick） | `trees_dir/trees.NNNN` | 〔程式 `src/cellcoal.c:1152, 1171@9edd973`〕 |
| 分支時間 | `times_dir/times.NNNN` | 〔程式 `cellcoal.c:1153, 1172`〕 |
| 每個 cell 的真實 haplotype（maternal＋paternal） | `true_haplotypes_dir/true_hap.NNNN` | 〔程式 `cellcoal.c:1156, 1167`；`output.c:595-596, 630`（輸出時分別取 MATERNAL、PATERNAL）〕 |
| 全部 site 的 genotype／haplotype | `full_genotypes_dir`、`full_haplotypes_dir` | 〔程式 `cellcoal.c:1157-1159`〕 |
| 每個 site 在 maternal／paternal 上的突變、deletion、cnLOH 次數 | site 資訊輸出 `numMutationsMaternal` 等 | 〔程式 `output.c:520-527`〕 |

### 5.4 觀測

- `snv_genotypes_dir`、`snv_haplotypes_dir`（加錯誤後或由 read 計數 ML 呼叫的 genotype）、`ML_haplotypes_dir`、`vcf_dir/vcf.NNNN`（read 計數與 genotype likelihood）、`catg_dir`、`pileup_dir`、`bulk_dir`（v2：所有腫瘤 cell 的 pooled 計數與真 VAF）〔程式 `cellcoal.c:1154-1180`；README〕。
- 錯誤：ADO、allelic imbalance、amplification error、sequencing error、doublet；depth Poisson 或負二項〔論文 "Simulation of Single-Cell Genomics Noise"〕。

### 5.5 指標

- 論文本身沒有評樹：範例只算「ML genotype 錯誤率、genotype 呼叫比例、SNV 數」對真值〔論文 Example〕。
- repo 附 CellPhy 推樹後算 RF 距離的範例（`examples/validation/rf_distance.py`）〔程式 檔案列表〕。v2 `--summary` 報 genotype 錯誤、SNV precision／recall〔README〕。

### 5.6 真實性檢查

- **主文沒有**和真實資料比的分析〔論文全文，關鍵字 empirical／real 內只有動機說明〕。Supplementary 本次沒讀。
- repo 測試只檢查觀測到的 ADO、genotype error、doublet、signature 頻率是否等於設定值，以及 pooled VAF 是否等於真 VAF〔程式 README "make test"〕。這是內部一致性。
- 作者在 Discussion 承認：中性 coalescent，沒有選擇；site 之間 read 計數獨立，沒有鄰近位點的 coverage 相關〔論文 Discussion〕。

### 5.7 haplotype／phase

- **有**，而且每個 cell 都分 maternal／paternal（`true_hap`）〔程式〕。這是本組唯一在真值檔裡逐 cell 寫出父／母兩條序列的工具〔推論，限本組項目〕。但 cell 間沒有 clone 層級標籤。

---

## 6. HeteroGenesis＋w-Wessim（Tanner 2019）與其 benchmark（Tanner 2021）

### 6.1 名稱、版本、評估對象

- 工具：Tanner G et al. 2019, *Bioinformatics* 35:2850, doi:10.1093/bioinformatics/bty1063（PMC6691334）。repo `GeorgetteTanner/HeteroGenesis` `4c9a142`、`w-Wessim2` `b3c3fa2`〔09 §4.6〕。
- benchmark：Tanner G, Westhead DR, Droop A, Stead LF. Benchmarking pipelines for subclonal deconvolution of bulk tumour sequencing data. *Nat Commun* 2021;12:6396. doi:10.1038/s41467-021-26698-7（PMC8569188）。評估 4 個 SNV caller（Mutect2、Strelka2、VarScan2、Lancet）、4 個 CN caller（Sclust、FACETS、Sequenza、TITAN）、5 個 CCF 工具（PyClone、PyClone-VI、FastClone、Ccube、Sclust）〔論文 2021 Introduction〕。

### 6.2 樹與規模（2021）

- HeteroGenesis v1.5；樹由使用者給：8 個 clone，`structure`＝"clone1,2,germline,clone2,1,clone1,clone3,3,clone1,…,clone8,1,clone5"〔論文 2021 Methods〕。
- 3 組參數（S1–S3，點突變率與 CNV 遞增）× 3 個重複；depth 30×、60×、100×、250×；purity 25–100%；共 80 個 WES 資料集〔論文 2021 Introduction、Abstract〕。
- 有 CN（aneuploidy 4、WGD 機率 0.333、somatic CNV）〔論文 2021 Methods〕。
- **有 read 層**：hg38 chr1–22；w-Wessim2＋ReSeq（NovaSeq 錯誤 profile）產生 151 bp PE exome read，約 134×；下採樣合併成 bulk；BWA-MEM 比對〔論文 2021 Methods〕。

### 6.3 真值

| 真值 | 檔案 | 證據 |
|---|---|---|
| 每個 clone 的變異清單與發生順序 | `cloneX_variants.txt`、JSON | 〔09 §4.6；論文 2019 §2.1〕 |
| 每條 copy 的序列 | FASTA | 〔09 §4.6〕 |
| phased major／minor CN | `cnv.txt` | 〔09 §4.6〕 |
| clone 與 bulk VCF：AF、TC、CN、PH（在 A 或 B copy） | `freqcalc.py` 輸出 | 〔09 §4.6；程式 `freqcalc.py:164, 186`〕 |
| 真值 CCF | 2021 以「含該變異的 clone 比例加總」計算 | 〔論文 2021 Results "CCF estimation"〕 |

### 6.4 觀測

- 每個 clone 與 germline 的 FASTQ → bulk BAM；benchmark 中再由 caller 產生 VCF、CN segment、purity／ploidy〔論文 2021 Methods〕。

### 6.5 指標（2021）

| 對象 | 指標 | 用到的真值 |
|---|---|---|
| SNV caller | precision、recall、F1、PR curve（分 exon 內、全基因組） | 真值變異位置 |
| CN caller | purity、ploidy 對真值；predicted vs true total／allelic CN heatmap | 真值 purity、ploidy、allele-specific CN |
| CCF | MADif＝每個 sample 等權的 |CCF_true − CCF_pred| 平均（逐 SNV，分「未分群」與「分群後」）；ARI | 真值 CCF、真值分群 |
| baseline | 「doubled VAF ÷ purity」與 K-means(k＝3) | — |

〔論文 2021 Results、Methods〕

- **沒有評估樹**："We did not attempt to assess methods for phylogenetic reconstruction as often multiple trees are outputted requiring manual curation"〔論文 2021 Discussion〕。

### 6.6 真實性檢查

- **只在 read 層、只對 coverage**：
  - 用 Agilent V4 probe 時，w-Wessim／Wessim on target 90.6%／90.0%，on or near target 99.6%／98.1%；真實 exome 約 65% on target〔論文 2019 §3.2〕。
  - 真實 WES（V5+UTRs，3 個資料集，各 70M reads）的 mode coverage 8×–29×；w-Wessim／Wessim 為 66×、80×〔同上〕。
  - 改用真實 WES read 當 probe 後：79.7% on or near target（真實資料 75.8%）、mode coverage 28×〔同上〕。
  - 作者以「match the distribution of reads seen in the real data」描述，沒有給門檻〔同上〕。
- 2021 用 ReSeq 的 NovaSeq 錯誤 profile 讓 read 錯誤接近真實〔論文 2021 Methods〕。
- **沒有比**：VAF 分布、clone 結構、突變數分布 vs 真實腫瘤〔在 2019、2021 全文關鍵字 real 內沒找到〕。
- 2021 承認：沒有模擬 neutral tail〔論文 2021 Discussion〕。

### 6.7 haplotype／phase

- 有：每個 SNV 落在 A 或 B copy（VCF 的 PH 欄），CN 也 phased〔09 §4.6〕。2021 的指標沒有用到 phase〔論文 2021 指標段〕。

---

## 7. MACHINA `simulate`（El-Kebir, Satas & Raphael 2018）

- 論文：*Nat Genet* 50:718–726, doi:10.1038/s41588-018-0106-z（PMC6103651）。程式 `elkebir-group/machina` HEAD `822330b`（`simulation.cpp` 行號引自 `16509b1`）〔09 §4.5〕。
- 樹與規模：agent-based 生長＋遷移；40 個模擬腫瘤，5 或 8 個 site，pattern mS／pS／pM／pR；每個 metastasis 1 個 bulk sample、primary 2 個；purity 1、200×；只有 SNV，沒有 CN〔論文 Online Methods "Validation of MACHINA on Simulated Data"〕。無 read 層。
- 真值：`T_seed*.tree`／`.dot`（clone tree）、`T_seed*.labeling`（vertex 的 site）、`G_seed*.tree`（migration graph）、`clustering_observed_seed*.txt`、`drivers_seed*.txt`〔09 §4.5，程式 `simulationmain.cpp:26-76`〕。
- 觀測：`reads_seed*.tsv`〔同上〕。
- 指標：clone tree 用 modified Robinson–Foulds 距離；migration graph 與真值比較；「mutations present in migrating clones」的 precision、recall；pS 情境下最小 migration labeling 中 pS 的比例（中位 0.52）〔論文 Online Methods〕。評估對象：neighbor joining、Treeomics、PhyloWGS、AncesTree。
- 真實性檢查：**沒有**。200× 只說「typical whole-exome sequencing」〔同上〕。
- phase：無〔09 §4.5〕。
- 後續：Miura 2020 直接重用 MACHINA 的 60 份 MA 資料〔§2.2〕。

---

## 8. tumopp（Iwasaki & Innan 2017）

- *PLoS One* 12:e0184229, doi:10.1371/journal.pone.0184229；repo `heavywatal/tumopp` `fcfa4e2`〔程式 README〕。
- 只讀 README：C++ 腫瘤生長模擬器（R 介面 rtumopp）。輸出細胞群體（細胞 id、祖先、座標等）〔推論：依 Miura 2020 描述與 README，未讀程式〕。
- 不產生 read：Miura 2020 自己在 tumopp 細胞上加 SNV 與 Poisson＋Binomial 計數〔論文 Miura 2020 Methods "TG datasets"〕。
- 真實性檢查、指標：本次沒查。

---

## 9. 近年回顧與 benchmark（2022–2026）

### 9.1 Lai, Liu, Scharpf, Karchin 2024「Evaluation of simulation methods for tumor subclonal reconstruction」

- arXiv 2402.09599（預印本；是否正式發表本次沒查）。PDF：`dl_bench/arxiv_2402.09599.pdf`。
- 內容：回顧 51 個模擬方法（9 個獨立工具：BAMSurgeon、MosaicSim、PSiTE、Pysubsim-tree、SCNVsim、Pysim-sv、CellCoal、SimSCSnTree、CNAsim；其餘是各方法自寫）〔預印本 Introduction 段〕。
- 主要發現〔預印本 Results 各段〕：
  - 42 個重建方法中只有 2 個用獨立模擬器（FastClone 用 DREAM、CellPhy 用 CellCoal）。
  - 只有 13 個提供模擬資料，11 個公開模擬程式。
  - 只有 3 個工具涵蓋全部 germline 與 somatic 變異類型。
  - coalescent 類沒有選擇；branching process 類沒有 clone 間不同 fitness。
  - 建議加入 long read（"enabling major improvements in phasing … allowing identification of subclones with allele-specific alterations"）。
- **真實性檢查：這篇回顧本身沒有做定量比較**（在全文關鍵字 real／compar 內，只有功能清單與建議）。它的推薦第 2 條是「reflect … phased germline and somatic alterations」〔預印本 Recommendations〕。
- 對本研究的意義〔推論〕：回顧也沒列出「模擬 vs 真實」的標準比較方法；這一塊在本組項目中是空的。

### 9.2 其他

- Tanner 2021 已在 §6。
- cancerSimCraft（bioRxiv 2024.12.11.627708）：標題寫「Comprehensive Ground Truth Tracking」，摘要提 CNV、SNV、WGD、clonal 與 single-cell 解析度〔只讀摘要〕。真值清單、read 長度、真實性檢查：摘要沒寫，本次沒讀全文。
- Srivatsa, Lei & Schwartz 2023（J Comput Biol, doi:10.1089/cmb.2023.0086）：coalescent clonal evolution＋read 生成模擬器〔只讀搜尋摘要〕。本次沒讀。

---

## 10. 沒找到／沒查

- **OncoLib、Tumorsim、Sc-Sim、SimClone**：在 Web 搜尋關鍵字 "OncoLib"、"Tumorsim"、"SCSIM"、"SimClone" ＋ tumor simulator 內沒找到同名工具（2026-11-20）。09 §9 先前也記錄 "TumorSim" 沒找到。需要使用者提供出處。
- **TNSim、CHESS**：機制已在 11、09 §7 分析。TNSim 沒有 CN、比例、樹的真值檔；CHESS 真值是細胞譜系，不是 clone tree〔09 §7、§9〕。這兩個都沒有方法比較的指標。
- **SMC-Het Synapse 真值檔實際內容**：要登入，沒看。
- **Supplementary**：Pairtree（S18–S21）、CellCoal、SCITE、HeteroGenesis（Box S1、Fig S5–S8）都沒讀。
- **Salehi** single-cell benchmark：沒定位到（見 §4.1）。
- 沒有執行任何模擬器或評分程式。

---

## 11. 跨項目整理〔推論，依上述各節〕

1. **真值的共同核心**：樹（parent）＋SNV→clone＋clone 比例（φ／CP）。所有 bulk benchmark 的指標都只用到這三項。CN、phase 真值即使存在（SMC-Het、HeteroGenesis、CellCoal），也沒有被任何「樹」指標用到；CN 真值只用在分層分析（SMC-Het）或 CN caller 評估（Tanner 2021）。
2. **樹指標都不是「整棵樹完全正確」**：SMC-Het 用四矩陣 Pearson；Pairtree 用 pairwise 關係 JSD（真值是「所有可行樹」）；Miura 用 MLTED、RF、TreeVec、突變對錯誤率；MACHINA 用 modified RF；SCITE 用 parent 錯誤數。只有 parent 錯誤數為 0 時才等於完全正確。
3. **真實性檢查是普遍缺口**：
   - 有做的只有兩類：read 層 coverage 分布（HeteroGenesis：on-target 比例、mode coverage）；下游結論一致性（SMC-Het 2020 用 1 個真實腫瘤 PD4120 比「深度—分數趨勢」與方法排名）。
   - 沒有一個項目比過「模擬 VAF／CCF 分布、clone 數、樹形分布」對真實腫瘤，也沒有一個項目定義「差多少算像」。
   - 參數取自真實資料（SMC-Het 的 5 類參數、Miura 的 2 棵病人樹、SCITE 的錯誤率範圍）是最常見的替代做法。
4. **phase 真值**：SMC-Het（phase 分 read pool，各一半，block 約 85 kb）、HeteroGenesis（A／B copy、PH 欄）、CellCoal（逐 cell maternal／paternal）有；Pairtree、Miura（釋出檔）、MACHINA、SCITE 沒有。所有項目的指標都沒用 phase。
5. **long read**：本組所有項目都是 short read 或只有計數。SMC-Het 2024 與 Lai 2024 都把 long-read phasing 列為未來方向。
