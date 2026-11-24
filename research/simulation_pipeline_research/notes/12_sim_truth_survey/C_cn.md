# C 組：copy number／event phylogeny 與 single-cell SNV＋CN 聯合方法——模擬器產生了哪些真值與觀測、被哪個指標用到

調查日期：2026-11-20。範圍：MEDICC2、Pharming（clonesim）、SCARLET、ConDoR、COMPASS、CONET、SCICoNE、Lazac、CNETML、MEDALT、DICE、sitka、SISTEM、CNT-MD，共 14 個。

## 證據與版本說明

- 論文全文的來源：
  - MEDICC2、Pharming：本機 `research/literature/papers/B05_medicc2_2022/fulltext.md`、`M04_pharming_2026/fulltext.md`。Pharming 只有 bioRxiv v1，不是 JCB 正式版。
  - SCARLET、ConDoR、COMPASS、CONET、SCICoNE、Lazac、CNETML、MEDALT、DICE、SISTEM：PMC 全文 XML（NCBI efetch），存成 `dl_cn/*.txt`。
  - Lazac S1 Text、SISTEM 補充 PDF、sitka PDF：都已下載到 `dl_cn/`。
- 程式：2026-11-20 shallow clone 到 `scratchpad/sim_truth_survey/repos_cn/`。**行號以 clone 當天的 HEAD 為準，HEAD 不一定是論文當時的版本**。各 repo 的 commit 寫在各節。
- 沒讀的部分，各節會標明。例如 COMPASS 的 Supplementary Note 4.1、CNT-MD 的 RECOMB 論文正文、MEDALT 的 Additional file。
- 標記：〔論文〕〔程式〕〔推論〕。「只讀摘要」會另外標明。

---

## 總表

| 方法 | 模擬器 | 真值項目（模擬器輸出） | 觀測（給方法的輸入） | 指標（用到哪項真值） | 證據層級 |
|---|---|---|---|---|---|
| **MEDICC2** (2022) | 自寫的基因組層模擬（樹形評估）；另有 `medicc/sim.py` 的 profile 層模擬（MED 正確性）。基因組層程式在 Zenodo 9b400ef 找不到（腳本註記 "Script TODO"） | 樹（隨機合併 leaf，以 diploid 為 root）；每個 leaf 的 haplotype-specific CN（2×22 條染色體 × 10 segment）。事件含 gain／loss、BFB、WGD、translocation、inversion | 真值 CN profile 直接當輸入，**無噪音** | GRF、RF、Quartet distance（只用樹 topology）；MED 與真實事件數比較 | 論文 pp.4–5、17–18；程式 Zenodo 9b400ef |
| **Pharming** (2026) | 同組的 **clonesim**（論文沒寫名稱；`elkebir-group/clonesim` f148511） | clonal tree；每節點、每 segment 的 (x,y) haplotype CN；每 SNV 的 (x̄,ȳ) 突變拷貝數（含 SNV 在哪條 haplotype、loss）；SNV→cluster→node；clone 比例；cell→node | per-cell、per-SNV 的 var／total read；per-cell 的 allele-specific CN（加 CN error） | cell placement accuracy（APR／IPR／CPR）、CNA tree recall（每 segment 整棵子樹完全相同）、SNV tree recall、genotype similarity、SNV loss F1。後兩者**忽略 allele specificity** | 論文 pp.6–9、15–19；程式 clonesim |
| **SCARLET** (2020) | 自寫，程式沒公開，repo 只放模擬資料 | 樹（25 頂點、k=4 個 CN profile）；完整 mutation matrix（含 loss 狀態）；supported loss set ℒ；cell→vertex | per-cell、per-locus 的 var／total read（Poisson 100×、beta-binomial ADO）；**CN profile 只是編號**（給真值 CN tree 或列舉） | mutation matrix error（Hamming）、pairwise ancestral relationship error（4 類關係，只算 gain） | 論文 STAR Methods；repo 資料 ff096ee |
| **ConDoR** (2023) | 自寫：`src/simulation_reads.py`（08c1161） | 樹（growing random network）；node×character 多狀態矩陣（含 loss）；per-cluster、per-locus **total CN**；cell→node；無噪音的 cell 矩陣 | var／total read（Poisson 50、beta-binomial s=15、缺值）；CN cluster 標籤；離散化 0／1／−1 矩陣（給其他方法） | normalized mutation matrix error、pairwise ancestral relation accuracy | 論文 Methods；程式 |
| **COMPASS** (2023) | 自寫：`Experiments/simulations/generate_synthetic_data.py`（8238988） | 樹（Prüfer）；每節點的 SNV 與 CNA（region、gain／loss／CNLOH、**每個 SNV 各自的 ref／alt allele**）；每節點每 SNV 的 ref／alt 拷貝數；node 機率；cell→node | per-cell region depth（NB，可不均勻）；per-SNV ref／alt read（含 dropout、doublet） | MP3 similarity（全部／只 SNV／只 CNA，CNA 標籤 = region＋類型，不含 allele）；cell assignment accuracy；CNA FPR／FNR | 論文 Results；程式。Supp Note 4.1 未讀 |
| **CONET** (2022) | 自寫：`conet/generative_model/`（`szczurek-lab/CONET` e90d962） | event tree（每節點一個 breakpoint pair 事件＋整數 CN）；cell attachment；cell×bin **total CN** 矩陣；breakpoint matrix | corrected counts（CN＋常態噪音，1% bin 隨機換 CN）→ 相鄰差值矩陣 | event／edge sensitivity、precision；CN-RMSE；breakpoint FPR／FNR；symmetric distance；ancestry／branching recall；Rand index | 論文 Methods |
| **SCICoNE** (2025) | 自寫：`scicone/simulations/`（992c2e8） | CNA tree（每節點：segment 與 CN 變化）；cell→node；cell×bin **total CN**（ground_truth.csv）；region 大小 | per-cell、per-bin read count（Dirichlet-multinomial，2–8 reads／bin） | Δ = 全部 cell×bin CN 的 RMSE；tree distance τ（以事件加權的 cell 對路徑距離，比較兩棵樹的距離矩陣） | 論文 §2.10；程式 |
| **Lazac** (2023) | 改寫過的 CONET 模擬器＋Cassiopeia birth–death 樹 | cell 樹（Newick／edgelist）；所有節點（含祖先）的 **total CN**（`cn_a`） | **真值 leaf CN 直接當輸入**（論文沒提到加噪音） | 正規化 RF、Quartet distance（TreeCmp） | S1 Text A.2、A.5；repo `data/` f543c1b |
| **CNETML** (2023) | 自寫 **CNETS**（`ucl-cssb/cneta` 452b95f） | 樹（coalescent＋LUCA＋normal tip、取樣時間）；tip 與內部節點的 total 或 **haplotype-specific CN**；事件清單（`-mut.txt`）；突變率；時間 | tip CNP（可選：加 CN error、相對 CN、clone 混合）；取樣時間 | 正規化 RF、branch score distance、率／年齡誤差、祖先狀態正確比例（用到 haplotype-specific 狀態） | 論文 Results、Methods；程式輸出檔名 |
| **MEDALT** (2021) | 自寫 birth–death＋GSR 模擬；在 KChen-lab/MEDALT（c95765f）沒找到模擬程式 | cell 生長樹；每個 cell 的 total CN（G=100 region）；FAA（fitness-associated alteration）位置 | 真值 CN，可加 Poisson(λ) 個 ±1 噪音 bin | lineage partitioning accuracy（LPA）；FAA 偵測 AUC | 論文 Methods |
| **DICE** (2024) | 借用：**CNAsim**（主要）、MEDICC2 模擬器、cnp2cnp 模擬器 | 真值 cell lineage tree；clone 成員；乾淨的 allele-specific CNP（CNAsim、MEDICC2）或 total CNP（cnp2cnp） | 加 boundary／jitter 噪音的 CNP（CNAsim）；MEDICC2 的資料無噪音 | 正規化 RF（unrooted）；clone F1（每個真值 clone 找 F1 最高的 clade，再平均） | 論文 Results、Methods |
| **sitka** (2023) | 借用：Mallory et al. 2020 模擬器（S90）；自寫 coalescent marker 模擬（S10／S130） | 樹（GBFBS Beta-splitting 或 Kingman coalescent）；cell×locus CN（S90）或 binary marker matrix（S10／S130）；loss／IS 違反事件 | 加 uniform、doubling、jitter 噪音的 CN 矩陣；或加 FP／FN 的 marker matrix | RF（S90：除以最差方法的分數）；與「best-possible tree」的 RF（S10） | PDF pp.12–19 |
| **SISTEM** (2025) | 自寫（`samsonweiner/sistem` 627f888） | clone tree、cell lineage tree、migration graph；allele-specific CNP（allele 0／1）；SNV（含 allele）；事件清單；read count | S.10 實驗：把模擬的 cell CNP 給 DICE-bar（補充文件沒提到加噪音） | NRFD（unrooted）、clone F1 | 補充 S.10；本機筆記 07 |
| **CNT-MD** (2017) | 自寫，生成程式沒公開，repo 只放資料（a23b0c4） | 樹（edges）；每節點的 **total CN** profile；事件清單（染色體、parent、child、start、end、±1） | 每個 bulk sample 的分數 CN（leaf profile 的混合） | `compare`：RF、delta M（推論是混合矩陣誤差）、leaf consistency | 程式 `src/compare.cpp:57–61`；論文正文未讀 |

---

## 1. MEDICC2（Kaufmann et al., Genome Biol 2022）

1. **模擬器**：自寫。有兩套：
   - **MED 正確性與速度測試**（Fig. 2a）：照 MEDICC2 自己的事件模型，在 profile 層模擬。Poisson(μ=10 或 20) 個事件；WGD 5%，gain／loss 各 47.5%；長度服從 Geometric(0.2)；序列長度 50〔論文 p.16–17 "MED speed and accuracy evaluation"〕。程式是 `medicc/sim.py:13 evolve()`〔程式：Zenodo 9b400ef；現行 GitHub `ICCB-Cologne/medicc2` 04e9bfe 也有 `medicc/sim.py`〕。
   - **樹重建評估**（Fig. 2b、Supp Fig. S3–S4）：作者強調「為了不偏向 MEDICC2」，改在**基因組層**模擬〔論文 pp.4、17〕。程式沒有公開：Zenodo 9b400ef 的 `Figures_Kaufmann_et_al_2021/Fig_2B_and_Supp_3.py:12` 只寫 "Due to the number of simulations the results were computed on a computing cluster, see Script TODO"。封存只有結果表 `data/Fig_2B_and_Supp_3.tsv`（欄位 `rf, grf, quartet`）〔程式〕。WebSearch「MEDICC2 genome evolution simulation code github」也沒找到〔2026-11-20〕。DICE 論文說它用了「MEDICC2 simulator」，但沒有給連結〔論文：DICE Methods〕。
2. **樹與參數**〔論文 p.17–18〕：
   - 樹：把 sample label 隨機兩兩合併，root 是 diploid。
   - 每條邊的事件數服從 Poisson(Δt·S·μ)，S=440 segment，μ∈{0.01, 0.025, 0.05}。
   - 基因組：「2 × 22 chromosomes (two sets of haplotypes)」，每條 10 個等長 segment。
   - 事件：整條染色體 gain／loss、focal loss、insertion、BFB（機率是其他事件的 10%）、WGD（大樹 0.000125；中樹 0／0.0125／0.065）、balanced 與 unbalanced translocation、inversion。
   - **haplotype 2 不允許 deletion**，用來避免 homozygous deletion。
   - leaf 數 N∈{5, 10, 15, 20, 50, 100, 250, 500}。每組參數 25 棵樹。
   - 沒有 SNV。沒有噪音（profile 直接由計數得到）。
3. **真值輸出**：樹 topology；每個 leaf 的 CN profile（「counting the number of copies of each segment」）。DICE 把 MEDICC2 模擬器的資料描述成 allele-specific CNP〔論文：DICE Methods〕。事件清單與 breakpoint 有沒有輸出：在 MEDICC2 論文與 Zenodo 封存中沒看到〔論文＋程式〕。
4. **觀測**：同上，真值 CN profile 直接輸入〔推論：論文沒有描述任何噪音步驟〕。
5. **指標**〔論文 p.18〕：
   - GRF（TreeDist）：讓「不完全相同的 split」也能算部分相似。
   - RF（ape）、Quartet distance（Quartet 套件）。
   - 三者都只比 topology，沒有比祖先 CN 或事件。
   - 另外比較 MED 和真實事件數：MED 是下界，Euclidean distance 的 r²=0.17〔論文 p.4、Supp Fig. S2〕。
   - 沒有報「完全正確的樹」的比例。
6. **真實資料**：PCAWG 2,778 例的 WGD 判定；10 例前列腺癌的 CN 樹與既有 SNV 樹比 RF（6/10 完全一致）；TNBC 單細胞〔論文 pp.6–11〕。
7. **haplotype 真值**：起始基因組是兩套 homolog，事件作用在某個 homolog 的 segment 上，所以 haplotype 標籤是**全基因組一致的實體 homolog 集合**〔論文 p.17＋推論〕。但 MEDICC2 本身的輸入 phasing 可以是 reference phasing 或 evolutionary phasing，兩者都不是讀段層級的 HP〔論文 pp.16–17〕。

## 2. Pharming（Weber et al., J Comput Biol 2026；bioRxiv v1）

1. **模擬器**：論文正文只寫 "We generated in silico experiments..."，**沒寫模擬器名稱**〔論文 p.6、p.15–16〕。同組公開的 `elkebir-group/clonesim`（f148511，2025-06-12）實作了論文描述的步驟：列舉 CNA tree、在 product graph 上合併、Dirichlet(2)、SNV 隨機 phase〔程式〕。所以判斷 Pharming 用的是 clonesim〔推論〕。Pharming repo 是 a740728。
2. **設定**〔論文 p.6、B.1.1〕：
   - n=1000 cell，m=5000 SNV，r=25 segment，k=5 個 mutation cluster。
   - coverage ∈ {0.01, 0.05, 0.25}×；CN error ∈ {0, 0.035}；每組 5 replicate。
   - 每個 segment 從允許的 CN 狀態集合中均勻抽一棵 CNA tree，再用 product graph 上的 random walk 併進 clonal tree。CNA 是 allele-specific 的 (x,y) 狀態轉移。論文沒有獨立的 WGD 事件類型〔推論〕。
   - SNV 以 Dirichlet(2) 分到 cluster 與 segment；truncal node 放一個 cluster，其他 node 最多一個。
   - **"Each SNV is phased at random"**，再沿樹演化（可因 CN loss 而 lost）。
   - clone 比例服從 Dirichlet，並用 rejection 設最小比例。
   - 噪音：total read ~ Poisson(coverage·CN/2)；論文寫 variant read 用 beta-binomial〔論文 B.1.1〕。但 clonesim HEAD 的 `singlecellgeneration.cpp:387–409` 用的是 **binomial**，p 已含 α_fp 錯誤率〔程式〕。版本差異未確認。
   - CN error：以機率 ε 對某個 cell 的某個 segment 隨機選一個 allele，改動 1 或 2 個拷貝〔論文 B.1.1〕。
3. **真值輸出**〔程式：clonesim `src/phylogeny.cpp:356–435` `writeFiles`〕：
   - `tree.tsv`：parent→child。
   - `node.tsv`：欄位 `node, segment, x, y, m, xbar, ybar, clusterIDofMutation`。這是每個節點、每個 segment 的 haplotype CN，加上每個 SNV 在 x／y 上的突變拷貝數。
   - `proportions.tsv`：clone 比例。
   - single-cell 階段另輸出 cell→cluster（`CELLASSIGNMENTS`）〔程式：`singlecellgeneration.cpp` 約 426–484〕。
   - SNV 落在 x 或 y：`phylogeny.cpp:601–619`。兩條 haplotype 都 >0 時用 `unif01 > 0.5` 決定；只有一條 >0 時就放在那條〔程式〕。
4. **觀測**：sparse 檔，欄位 `segment, mutation, cell, varReads, totReads`；cells 檔，欄位 `segment, cell, copiesX, copiesY`，含 CN error〔程式：`singlecellgeneration.cpp` 約 438–466〕。
5. **指標**〔論文 p.7–8、B.2.1〕：
   - **cell placement accuracy**：cell 對分成 ancestral、clustered、incomparable 三類，算各類的 recall（APR、CPR、IPR），再以真值樹中各類 pair 數加權平均。用到真值樹與 cell→node。
   - **CNA tree recall**：每個 segment ℓ，從 clonal tree 收縮 (x,y) 沒變的邊，得到 S[ℓ]，節點標 (x,y)。算推論與真值 S[ℓ] **完全相同**的 segment 比例。用到 haplotype-specific CN。這是「每個 segment 的完整子樹是否完全正確」。
   - **SNV tree recall**：每個 SNV 收縮出 SNV tree，節點標 (x, y, ρ)，ρ = 是否有突變。**忽略 allele specificity 與 multiplicity**。算完全相同的比例。
   - **genotype similarity**：n×m genotype 矩陣的 1 − 正規化 Hamming 距離。忽略 allele-specificity，但計入突變拷貝數。
   - **SNV loss F1**：真值與推論中「在某條邊 lost」的 SNV 集合，算 precision、recall、F1。
   - 另外報 cell 分群的 ARI（中位數 0.97–0.98）。
   - **沒有任何指標評估 SNV 落在哪條 haplotype**（x̄ 或 ȳ）〔論文＋推論〕。
6. **真實資料**：TNBC TN3、TN1（ACT）、ovarian DLP+。都沒有真值，只做 CMB 與 pooled VAF 的一致性檢查〔論文 pp.9–11〕。
7. **haplotype 真值**：x／y 是「相對兩條 germline haplotype」的標籤，**但只在每個 segment 內有意義**。clonesim 的 segment 是抽象單位，彼此獨立，沒有染色體歸屬，所以跨 segment 的 x 是否同一條親本染色體沒有定義〔程式：每個 segment 各自抽 CNA tree，`simulatemain.cpp:140–145`〕〔推論〕。SNV 的 phase 以 50% 獨立隨機決定〔論文 p.16＋程式〕。這與本 repo diplosim 的「每個 SNV 獨立、50% 選 HP」設定相同〔推論〕。

## 3. SCARLET（Satas et al., Cell Systems 2020）

1. **模擬器**：自寫。repo `raphael-group/scarlet`（ff096ee）只有 `data/simulations/`（50 組 `perfect_data/tree.*.{B,S,T}` 與 `scarlet_input/tree.*.B`），**沒有生成程式**〔程式：用 `grep -ri simul code/` 沒找到〕。
2. **設定**〔論文 STAR Methods "Simulation Details"〕：
   - 50 棵樹，每棵 m=20 個 mutation、k=4 個 CN profile。
   - 25 個頂點隨機分到 trunk（線性）或某個 CN profile 的子樹。
   - 每條 CN profile 改變的邊，抽 supported loss 集合 |ℒ| ~ Poisson(0.2m)，每個 locus 以 0.5 機率 loss（每個 mutation 最多 lost 一次），結果是 1–8 個 loss。
   - 100 個 cell 隨機掛在頂點上。
   - 噪音：total read ~ Poisson(100)；沒突變時 Binomial(t, ε=0.001)；有突變時用 Beta(0.25, 0.25) 的 beta-binomial，模擬 ADO≈0.15。
   - 擴充實驗：m≤100、k≤10；CN profile 的 merge／split 錯誤〔論文 Results〕。
   - 沒有 segment／bin、沒有 WGD、沒有 CN 數值。
3. **真值**：
   - `perfect_data/tree.i.T`：100×20 矩陣，值 0／1／2，2 推論是 lost。
   - `tree.i.B`：無噪音的 binary mutation matrix。
   - `tree.i.S`：每對 CN profile 間的 supported loss，例如 `0,2,i,p,q`。
   - 以上檔案語意來自檔案內容〔推論〕。真值 CN tree 有給 SCARLET 用（"True CN Tree" 模式）〔論文〕。
4. **觀測**：`scarlet_input/tree.i.B` 是 CSV，每個 cell 一列：`c`（CN profile 編號）加上每個 locus 的 `_v`／`_t` read〔程式：資料檔〕。另給真值的 cell CN profile 與 ℒ〔論文 Results〕。
5. **指標**〔論文 Results〕：
   - mutation matrix error M = (1/mn) Σ|b − b̂|。
   - pairwise ancestral relationship error：mutation pair 的 4 類關係（同邊、a 祖先、a′ 祖先、不相容），算不同的比例。只算 gain。
   - 46/50 例的「未知 CN tree」解和「給真值 CN tree」解相同，這是解與解的一致性，不是和真值比。
6. **真實資料**：CRC2（Leung 2017）轉移性結直腸癌 targeted scDNA-seq，結論是 monoclonal seeding〔論文〕。
7. **haplotype 真值**：沒有。CN 只是 profile 編號，不分 allele〔論文＋程式〕。

## 4. ConDoR（Sashittal et al., Genome Biol 2023）

1. **模擬器**：自寫，`raphael-group/constrained-Dollo` 的 `src/simulation_reads.py`（08c1161，2024-08-21）〔論文 Code availability＋程式〕。
2. **設定**〔論文 Methods "Simulation details"〕：
   - n∈{25, 50, 100} cell，m∈{25, 50, 100} mutation，p∈{3, 5} 個 CN cluster，k∈{1, 2, 3}（最大 loss 數）。每組 5 個 instance。
   - 樹用 growing random network 產生，共 m+p 條邊。邊標成 mutation gain 或 cluster 改變。cluster 改變的邊上，祖先 mutation 以 λ=0.8 機率 lost。
   - CN：每個 locus 的 **total CN** 0–8。loss 邊上 CN 必然下降〔論文〕。
   - 程式細節：
     - root CN 用 `randint(max_cn − max_losses − 1) + max_losses + 1`（`simulation_reads.py:90`），和論文的「0–8 均勻」不同。
     - **從未 lost 的 mutation**，每個 cluster 的 CN 各自隨機重抽（`:127–132`）。所以這些 locus 的 CN 不沿樹遺傳〔程式〕。
   - 噪音：Poisson(50) 的 total read；beta-binomial（s=15）的 variant read，含 α_fp、α_fn=0.001；缺值〔論文＋程式 `:186–203`〕。
3. **真值輸出**〔程式 `:232–268`〕：
   - `_tree_edgelist.csv`、`_tree.newick`、`_tree.dot`（含 cell）。
   - `_multi_state_tree_node_character_matrix.csv`：每個樹節點的 0／1／2+ 狀態，加 cluster_id。
   - `_multi_state_character_matrix.csv`：每個 cell 的多狀態。
   - `_character_matrix_without_noise.csv`。
   - CN 矩陣 R 會在 SCARLET 的輸入檔 `_copynumbertree_scarlet.txt` 中使用〔程式 `:288`〕。
4. **觀測**：
   - `_read_count.csv`、`_variant_count.csv`（含缺值）。
   - `_character_matrix.csv`（離散化結果，門檻 r_t=10、q_t=5、y_t=0.1）。
   - 給 SCITE、SPhyR、SiFit、PhiSCS 的轉檔。
   - ConDoR 本身只拿 CN **cluster 標籤**，不拿 CN 數值；SCARLET 則拿到真值 CN 與 CN tree〔論文〕。
5. **指標**〔論文 Results、Methods〕：
   - normalized mutation matrix error：同 SCARLET。
   - pairwise ancestral relation accuracy：mutation pair 的 4 類關係。論文寫 E=1 表示「只看 gain 邊時兩棵樹相同」。這是唯一能對應「整棵樹（gain 部分）完全正確」的說法，但結果只報中位數，沒報完全正確的比例〔論文〕。
6. **真實資料**：PDAC 多區域 Tapestri，另有 CRC 的 WES／targeted 資料〔論文〕。
7. **haplotype 真值**：沒有，只有 total CN〔程式：R 是 cluster×locus 的整數矩陣〕。

## 5. COMPASS（Sollier et al., Nat Commun 2023）

1. **模擬器**：自寫，`cbg-ethz/COMPASS` 的 `Experiments/simulations/generate_synthetic_data.py`（8238988）＋Snakefile〔論文 Code availability＋程式〕。詳細說明在 Supplementary Note 4.1，**未讀**（PMC XML 沒有包含）。
2. **設定**〔論文 Results〕：
   - 3000 cell、30 region、6 個 node 的樹，SNV 與 CNA 數不同。每組 50 棵樹。
   - coverage 分均勻與不均勻兩種。另有 doublet 與 Dirichlet 濃度的實驗。
   - 程式細節：
     - 樹：Prüfer code（`:14–29`）。
     - SNV 分到 region（`:41–48`）。
     - 事件分到 node，每個 node 至少一個事件（`:55`）。
     - CNA 類型 −1／0／+1，對應 loss／CNLOH／gain。只有 region 內有 het SNV 時才允許 CNLOH（`:72–90`）。
     - read depth：region weight × CN／2，Gamma-Poisson（`:182–191`）。
     - allele dropout：每個 SNV 一個 dropout rate，每個拷貝各自 dropout（`:145–200`）。
     - alt read：beta-binomial，含 1% 錯誤率（`:205–211`）。
     - doublet（`:170–173`）。
   - 沒有 WGD〔程式〕。
3. **真值輸出**：
   - `_treeTRUE.gv`：節點上的 SNV、CNA 標籤（Gain／Loss／CNLOH＋region），以及 node 比例〔程式 `:309–333`〕。
   - `_cellAssignmentsTRUE.tsv`（`:337`）。
   - 記憶體中有每節點、每 SNV 的 `n_ref_allele`、`n_alt_allele` 拷貝數（`:95–139`）。是否寫檔沒有逐一核對。
4. **觀測**：`_variants.csv`（每 cell 的 `ref:alt`）、`_regions.csv`（region depth）；另有給 BiTSC2 的 `_DP.csv`、`_AD.csv`、`_segments.csv`，以及給 SCITE 的 genotype 矩陣（以 VAF 門檻 0.17／0.88 判定）〔程式 `:212–298`〕。
5. **指標**〔論文 Results＋程式〕：
   - **MP3 similarity**：每個 SNV 一個 label，每個 CNA 一個 label（region＋類型）。程式 `compute_MP3.py:83–91` 把 CNA 存成 (region, ±1／0)，**不含 allele**。分別算全部、只 SNV、只 CNA 三種。
   - **cell assignment accuracy**：把推論節點對應到 genotype 最相似的真值節點，再算 cell 被指派到正確節點的比例。
   - **CNA FPR／FNR**：另外區分「有 SNV 支持的 CNA」。
6. **真實資料**：AML Tapestri 資料。CNA 用 bulk ASCAT 或 CNVkit 做正交驗證〔論文 Fig. 4–5〕。
7. **haplotype 真值**：**只在單一 SNV 位點內定義**。CNA 的 `alleles` 是每個 SNV 各自的 ref／alt 拷貝（0=ref、1=alt）。同一 region 的不同 SNV 各自用 `randint(0,2)` 選（`:87`），所以沒有跨位點一致的 haplotype〔程式＋推論〕。論文描述 CNA 是 allele-specific，「可影響兩個 allele 之一」〔論文 Fig. 1A〕。

## 6. CONET（Markowska et al., Genome Biol 2022）

1. **模擬器**：自寫，`szczurek-lab/CONET` 的 `python/conet-py/conet/generative_model/`（e90d962，2022-10-19）：`event_tree_generator.py`、`cn_sampler.py`、`counts_generator.py`〔程式〕。論文 Figs. 2–3 是否用這版程式，論文沒有逐檔指明〔推論〕。
2. **設定**〔論文 Methods〕：
   - 樹大小 t∈{20, 40}；bin 數 1500 或 10,000，都在**同一條**理論染色體上；cell 數 200 或 1000。
   - 樹：trunk 長度取 [0.1t, 0.4t]，其餘從所有可能的樹均勻抽。
   - 每個節點的標籤是 (breakpoint pair 事件, cn)，cn∈{0, 1, 3, 4}。
   - cell 掛到節點的機率與節點深度成正比。
   - 噪音：
     - corrected count = CN + N(0, σ²_cn) 或 N(0, 2σ²_cn)。σ 由 SA501X3F 擬合。
     - 每個 bin 以 0.01 機率改用隨機 CN。
     - 最後轉成相鄰 bin 的差值矩陣。
   - 沒有 SNV、沒有 WGD。
3. **真值**：
   - event tree（事件 = breakpoint pair，加上 CN）。
   - cell attachment。
   - cell×bin **total CN** 矩陣。
   - breakpoint matrix H（bin 與左鄰 CN 不同時記為 1）。
   - `counts_generator.generate_data` 回傳 `counts, attachment, CONET 格式的 corrected counts, brkp_matrix`〔程式 `counts_generator.py:19–36`〕。
4. **觀測**：corrected counts 與差值矩陣；candidate breakpoint，可給真值（"known"）或由 HMMCopy／CBS 找〔論文〕。
5. **指標**〔論文 Methods〕：
   - event sensitivity、event precision：推論與真值的事件集合交集。論文對 sensitivity 和 precision 的定義與一般用法相反，原文如此。
   - edge sensitivity、edge precision：邊集合的交集。
   - CN-RMSE。
   - breakpoint FPR／FNR、symmetric distance：每個 cell 錯幾個 breakpoint。
   - ancestry recall、branching recall：cell 對的祖先關係與分支關係。
   - Rand index：cell 分群。
   - 樹大小 |T|。
6. **真實資料**：SA501X3F 乳癌 xenograft 260 cell。另一組 TN2（Minussi）只在 MEDICC2 的 TNBC 分析中出現，CONET 這裡只用 SA501X3F〔論文〕。
7. **haplotype 真值**：沒有，只有 total CN。CONET 的模型本身也只看 breakpoint 有無〔論文〕。
8. **補充**：SCICoNE 2025 指出，CONET 的模擬「implicitly providing CONET with effectively much higher read-depth data」，所以 CONET 在 SCICoNE 的模擬中表現很差〔論文：SCICoNE §3.2、Supp Appendix E 未讀〕。

## 7. SCICoNE（Kuipers et al., Bioinformatics 2025）

1. **模擬器**：自寫，`cbg-ethz/SCICoNE` 的 `scicone/simulations/run_simulations.cpp`、`Simulation.h`（992c2e8）〔程式〕。
2. **設定**〔論文 §2.10〕：
   - 10,000 bin，切成 40 或 80 個 segment。
   - 樹 n=20 個節點，結構均勻抽樣。
   - 每個節點：影響的 segment 數 ~ Poisson(0.1)+1；每個 segment 的拷貝變化 ~ Poisson(0.2)+1，正負號均勻。違反生物限制（例如負的 CN）就拒絕重抽。每組 40 棵樹。
   - 400 cell，均勻掛到節點。
   - reads：每 cell 2、4 或 8 reads／bin，Dirichlet-multinomial（ν=4）。
   - 另有線性樹的收斂實驗。沒有 SNV。
3. **真值**〔程式 `Simulation.h:224–281`〕：
   - `_cell_node_ids.tsv`：cell→node。
   - `_ground_truth.csv`：cell×bin total CN。
   - `_tree.txt`：產生資料的樹，節點含 region 的 CN 變化。
   - `_region_sizes.txt`。
4. **觀測**：`_d_mat.csv`，cell×bin 的 read count〔程式 `Simulation.h:268`〕。
5. **指標**〔論文 §2.10〕：
   - **Δ**：所有 cell×bin 的真值 CN 與推論 CN 的 RMSE。作者明說用 Δ 而不用樹結構距離，是因為比較方法多數不產生 CNA tree。
   - **tree distance τ**：cell 對 (i,j) 在樹上的路徑距離 d_ij = 經過的每個事件 × 影響 bin 數，再正規化。τ = 兩棵樹的 d_ij 矩陣差的 RMS。用到真值樹的事件與 cell attachment。
6. **真實資料**：SA501X3F 260 cell；10x 乳癌資料〔論文 §3.1〕。
7. **haplotype 真值**：沒有，只有 total CN〔論文＋程式〕。

## 8. Lazac（Schmidt et al., PLoS Comput Biol 2023）

1. **模擬器**：借用後修改。"modified version of CONET's copy number phylogeny simulator"。拓樸改用 **Cassiopeia** 的 forward birth–death 模型（fitness 1.3，initial birth scale 0.5），事件仍用 CONET 的程式抽〔論文：S1 Text A.2〕。修改後的程式沒有放進 repo；repo 只有模擬資料〔程式：`raphael-group/lazac-copy-number` f543c1b `data/README.md`〕。
2. **設定**：
   - leaf n∈{100, 150, 200, 250, 600}，loci l∈{1000, 2000, 3000, 4000}，seed 0–6。
   - S1 Text 寫共 140 個 instance；repo README 寫 168 個（多了 n=300）〔論文 vs 程式，不一致〕。
   - 事件與 CN 類型同 CONET 模擬器〔推論〕。
3. **真值**：
   - `_tree.newick`、`_edgelist.csv`。
   - `_full_cn_profiles.csv.gz`：**含祖先節點**的 CN，欄位 `node, chrom, start, end, cn_a`。只有一欄 CN，即 total〔程式：資料檔〕。
4. **觀測**："sampled the ground truth copy number states on the leaves ... to obtain our copy number profiles"。**沒提到加噪音**〔論文：S1 A.2〕。
5. **指標**：TreeCmp 的正規化 RF 與 Quartet distance，只用 topology〔論文：S1 A.5、Fig. 2〕。真值祖先 CN 有輸出，但在評估中沒有用到〔推論〕。
6. **真實資料**：DLP+ 28 個乳癌與卵巢癌樣本（Funnell 2022），和 sitka 樹與 clone 註記比較一致性〔論文 §3.3〕。
7. **haplotype 真值**：沒有，只有 total CN。

## 9. CNETML（Lu et al., Genome Biol 2023）

1. **模擬器**：自寫 **CNETS**，在 `ucl-cssb/cneta` 的 `code/cnets.cpp`（452b95f）〔論文＋程式〕。
2. **設定**〔論文 Results、Methods〕：
   - 樹：coalescent（基本或指數成長），加上 LUCA 與一個 normal tip。可加不同取樣時間（dt）。多數實驗是 n=5 個 sample，屬於多區域 bulk。
   - 兩種模式：
     - **(a) site 模式**：直接用轉移矩陣 P(l) 演化 CNP，和推論模型完全相同。多數測試用這個模式。
     - **(b) waiting-time 模式**：500 kb bin，每條體染色體的 bin 數照 QDNAseq（總共 4,401 bin）。事件有 segment duplication（tandem 或 interspersed）、deletion、chromosome gain／loss、WGD。
   - cmax=6 或 8。
   - u=e ∈ {0.0001 … 1}，單位是「每個 haplotype、每個 site、每年」。
   - 噪音（可選）：
     - 比例 f_e 的 site 換成 Poisson(原 CN) 的值。
     - 相對 CN。
     - clone 混合：原始資料當 clone，再用 Dirichlet 混合出 sample。
   - 沒有 SNV。
3. **真值輸出**〔程式 `cnets.cpp:299–427`、`:960–1111`〕：
   - `-tree.txt`、`-tree.nex`、`-tree-nmut.nex`：樹與每條邊的事件數。
   - `-cn.txt.gz`：tip 的 total CN。
   - `-allele-cn.txt.gz`：tip 的 haplotype CN。
   - `-inodes-cn.txt.gz`、`-inodes-allele-cn.txt.gz`：**內部節點**的 CN。
   - `-rcn`／`-allele-rcn`：相對 CN。
   - `-rel-times.txt`：取樣時間。
   - `-info.txt`。
   - `-mut.txt`：事件清單，只在 waiting-time 模式輸出。
4. **觀測**：tip 的 total 或 haplotype-specific CNP（可加錯誤或混合），加上取樣時間。
5. **指標**〔論文 Results〕：
   - 正規化 RF（phangorn `treedist`）。
   - branch score distance：以年為單位。
   - duplication／deletion 率與 LUCA 年齡的估計誤差。
   - **祖先狀態正確比例**：每個內部節點正確還原的狀態數除以 unique variant site 數，再平均。在 haplotype-specific 輸入下，這項用到 haplotype CN 真值〔論文 Fig. 3 標題 "total or haplotype-specific CNPs"〕。
6. **真實資料**：2 位 Barrett's esophagus 病人的多時間點 sWGS（QDNAseq）〔論文 "Application to Barrett's oesophagus patients"〕。
7. **haplotype 真值**：
   - waiting-time 模式：「diploid genome G_d=[G,G] ... making a copy of G to represent the other haplotype」。事件選定某一條 haplotype。haplotype CN 是「across the specific haplotype」的加總，所以標籤**全基因組一致**〔論文 Methods〕。
   - site 模式：haplotype-specific 狀態的初始值寫成「4」，推論是 (1,1) 在狀態列舉中的索引〔論文＋推論〕。

## 10. MEDALT（Wang et al., Genome Biol 2021）

1. **模擬器**：自寫。在 `KChen-lab/MEDALT`（c95765f）檔案列表中**沒找到模擬程式**〔程式〕。
2. **設定**〔論文 Methods〕：
   - birth–death Markov 過程，b=0.69、d=1−b。100 次獨立模擬，每次約 200 cell。
   - CNA 數 K ~ Poisson(Δt·μ·G)，G=100 region，μ∈{0.02, 0.05, 0.1, 0.15, 0.2}。
   - GSR 類型用多項分布決定：TER 0.1、DEL 0.1、UT 0.15、TD 0.5、ID 0.05、BFB 0.1。
   - 大小 ~ zero-truncated Geometric(0.5)。只有單拷貝 ±1。
   - FAA：每代以 Bernoulli(0.5) 決定是否發生；被選中的 cell 的 birth rate 加 U(0,1)。
   - 噪音：每個 cell 有 Poisson(λ) 個 bin 做 ±1，λ∈{0, 2, …, 10}。
   - 主文說模擬了 genome doubling 等機制〔論文 Results〕，但 Methods 的 GSR 清單沒有 WGD。不一致，原因未確認。
3. **真值**：cell 生長樹（rooted directed tree，cell 是節點）；每個 cell 的 CN 序列；FAA 標記。
4. **觀測**：每個 cell 的整數 CN（真值或加噪音）。
5. **指標**〔論文 Methods〕：
   - **LPA**：把樹轉成 dendrogram，移除每條枝得到所有二分 lineage。LPA = 預測的 lineage 中也存在於真值的比例。這是 split 的 precision，接近 RF 的一側。
   - **FAA 偵測 AUC**：以 −log(min p) 為分數，對照真值 FAA。
6. **真實資料**：scDNA-seq 與 scRNA-seq（inferCNV）資料，以 LSA 找 fitness-associated CNA〔論文〕。
7. **haplotype 真值**：沒有，只有 total CN。

## 11. DICE（Weiner & Bansal, Life Sci Alliance 2024）

1. **模擬器**：借用三套〔論文 Results、Methods〕：
   - **CNAsim**（Weiner & Bansal 2023a，同一作者）：主要資料。
   - **MEDICC2 simulator**：預設參數，μ=0.05，100／250／500 cell，有或沒有 WGD，也試了更多 bin。
   - **cnp2cnp simulator**：單一 haploid 染色體，有簡單的錯誤模型。
   - 模擬資料在 Zenodo（Weiner & Bansal 2023b）。
2. **設定**（CNAsim）〔論文 Methods〕：
   - coalescent 樹，預設 250 cell；22 條 hg38 染色體；region 1 kb，bin 1 Mb。
   - 事件：segmental CNA、chromosome-arm 與整條染色體 CNA、WGD。
   - clone 由一組 chromosomal CNA 定義，c∈{0, 2, 4, 6}。
   - 噪音：
     - boundary model：segment 邊界伸縮，r_b∈{0, …, 0.15}。
     - jitter model：r_j∈{0, …, 0.15}。
     - 預設 low 為 r_b=0.02、r_j=0.1；high 為 r_b=0.04、r_j=0.1。
   - 噪音參數照 Mallory 2020a 報告的 breakpoint precision／recall 範圍校準。
3. **真值**：cell lineage tree、clone 成員、乾淨的 CNP（allele-specific）〔論文〕。
4. **觀測**：CNAsim 的 noisy CNP。MEDICC2 模擬器的資料「cannot simulate noisy CNPs, ... all MEDICC2 datasets are noise-free」〔論文〕。
5. **指標**〔論文 Results〕：
   - **NRFD**：unrooted RF ÷ 兩樹 nontrivial bipartition 總數。
   - **clone F1**：對每個真值 clone，在推論樹中找 F1 最高的 clade，再對所有 clone 平均。
   - 都只用樹與 clone 成員，不用 CN 或事件。
6. **真實資料**：Funnell 2022 的 35 個乳癌與卵巢癌 DLP+ 樣本；Navin 2011。和原論文的 clone 比 F1〔論文〕。
7. **haplotype 真值**：CNAsim 與 MEDICC2 模擬器產生 allele-specific CNP〔論文 Methods〕。DICE 把它們「直接」給 MEDICC2、Lazac、WCND 和 DICE。MEDALT、sitka、cnp2cnp 拿到的是 allele 加總後的值〔論文〕。CNAsim 的 allele 標籤是否全基因組一致，本輪沒讀 CNAsim 程式〔未核對〕。

## 12. sitka（Salehi et al., Peer Community J 2023）

1. **模擬器**：
   - S90：借用 **Mallory et al. 2020** 的模擬器產生樹與 CNA，再用自寫的噪音步驟〔論文 §2.5.3，PDF p.18–19〕。
   - S10、S130：自寫，Kingman coalescent 加 phangorn／phyclust 套件〔論文〕。
2. **設定**：
   - **S90**：
     - 500–3000 cell × 約 400／600／800 marker，共 90 組。
     - GBFBS Beta-splitting 樹，α=β ∈ {−0.9, …, −0.1}。
     - CNA 數 ~ Poisson，大小 ~ Exponential。root CNA 倍率 8；whole amplification rate 0.5，原文為 "rate of an allele chosen to be amplified"。
     - 噪音：
       - uniform：FPR ∈ (0.001, 0.01)，FNR ∈ (0.01, 0.03)。
       - doubling：p_d ~ U(0.03, 0.07)，整列乘 2。
       - jitter：p_j ~ U(0.3, 0.7)。
   - **S10／S130**：直接產生 binary marker matrix（每個 locus 選一條枝），加 FP／FN；S130 再加 marker loss 與 infinite sites 違反。
3. **真值**：
   - S90：cell 樹、cell×locus CN 矩陣（S90 第一步的輸出）。
   - S10／S130：樹、無噪音的 marker matrix、loss／IS 違反事件。
4. **觀測**：加噪音的 CN 矩陣（sitka 內部轉成 changepoint marker），或加噪音的 marker matrix。
5. **指標**：
   - S90：RF 距離，再除以同一資料集最差方法的分數。比較方法含 UPGMA、WPGMA、NJ、HDBSCAN、BME、OME、uniform random tree〔論文 p.12〕。
   - S10：和「best-possible tree」比 RF。best-possible tree 是從無噪音、無違反的 marker matrix 建的 perfect phylogeny。因為零事件的邊無法識別，所以不直接和真值樹比〔論文 p.13〕。
   - S130：估計違反率〔論文 Fig. 9〕。
6. **真實資料**：3 組單細胞資料，含新的 PDX 系列〔論文摘要〕。
7. **haplotype 真值**：sitka 只用 total CN 的 changepoint。Mallory 模擬器的 allele 層細節本輪沒讀〔未核對〕。

## 13. SISTEM（Weiner & Bansal, Bioinformatics 2025）

1. **模擬器**：論文本身就是模擬器（`samsonweiner/sistem` 627f888）。模擬器細節見本機 `research/simulation_pipeline_research/notes/07_SISTEM.md`。
2. **建樹評估設定**〔論文補充 S.10〕：
   - 100 個單一腫瘤 instance，chromosome-arm selection 模型，selection 係數 ~ U(−0.25, 0.25)，族群到 5×10⁶ cell 時停止。
   - 每個 instance 做 50 種 passenger CNA rate（0.01–0.5），每種取 100 cell，共 5,000 組資料。
   - 有沒有 SNV 不影響這個實驗。
3. **真值**〔07 §5，程式〕：
   - `clone_tree.nwk`、cell lineage tree、migration graph。
   - `CNA_events.tsv`：事件記在產生它的節點上，含 Allele。
   - `observed_CNPs.tsv`／`ancestral_CNPs.tsv`：Hap CN 分 allele 0／1。
   - `SNV_events.tsv`：含 Allele。
4. **觀測**：S.10 把「simulated CNPs of the cells」交給 DICE-bar，補充文件沒提到加噪音〔論文〕。SISTEM 也能輸出 read count 與 single-cell reads〔論文 §2〕。
5. **指標**〔論文 S.10〕：NRFD（unrooted）、clone F1（定義同 DICE）。只用樹與 clone 成員。
6. **真實資料**：MSK-MET 只用來調整突變模式（S.11），不是建樹驗證〔論文〕。
7. **haplotype 真值**：allele 0／1 是起始兩個 homolog。複製出來的拷貝繼承來源的 allele，所以**全基因組、所有 clone 一致**〔程式：07 §7〕。但 S.10 的建樹評估沒有用到 allele 真值〔論文〕。

## 14. CNT／CNT-MD（Zaccaria et al., RECOMB 2017）

1. **模擬器**：自寫。repo `raphael-group/CNT-MD`（a23b0c4，2018）只放 `data/sim/` 的輸入與真值，**沒有生成程式**〔程式：README "Available data"〕。**論文正文未讀**，以下只根據 repo。
2. **設定**〔程式：README〕：
   - `1chr`／`4chr`：每條染色體 20 segment，未知 leaf 數 k∈{4, 6, 8}，sample 數 m∈{2, 5, 10}。
   - `full-genome`：22 條染色體，segment 長度分布照 Gundem 2015 前列腺癌；k=4。
3. **真值**〔程式：`data/sim/1chr-true/*.true`〕：
   - `#PROFILES`：每個節點（含祖先）的 **total CN**。
   - `#EDGES`：樹。
   - `#EVENTS`：每行是（染色體、parent、child、start、end、±1），即事件發生在哪條邊與 segment 範圍。
4. **觀測**：`*.samples`，每個 bulk sample、每個 segment 的分數 CN（leaf profile 的混合）〔程式〕。
5. **指標**：`compare` 輸出 Δ(T₁)、Δ(T₂)（樹的事件成本）、**RF**、**delta M**、**leaf consistency**〔程式 `src/compare.cpp:57–61`〕。delta M 推論是混合矩陣（leaf 比例）的誤差；精確定義要讀論文，本輪未讀。CNT（2016，單 sample 的 CNT 問題）沒有查。
6. **真實資料**：Gundem 2015 前列腺癌 A10、A22、A29、A31〔程式：README〕。
7. **haplotype 真值**：沒有，只有 total CN。

---

## 跨方法整理

### A. 「真值」分三層，各方法只用到其中一部分

| 真值層 | 有輸出的方法 | 指標實際用到的方法 |
|---|---|---|
| 樹 topology（leaf 二分） | 全部 | MEDICC2、Lazac、DICE、SISTEM、sitka、CNETML（RF 類）；MEDALT（LPA） |
| 節點與事件（事件在哪條邊、祖先 CN） | CONET、SCICoNE、COMPASS、Pharming、CNETML、CNT-MD、SISTEM、Lazac（祖先 CN） | CONET（event／edge P/R）、COMPASS（MP3 含 CNA）、Pharming（CNA／SNV tree recall）、SCICoNE（τ 以事件加權）、CNETML（祖先狀態比例） |
| cell 指派 | 單細胞方法都有 | Pharming（APR／IPR／CPR、ARI）、CONET（ancestry／branching recall、Rand）、COMPASS（cell accuracy）、DICE／SISTEM（clone F1）、SCARLET／ConDoR（間接，透過 mutation matrix） |
| per-cell CN 數值 | CONET、SCICoNE、Pharming、MEDALT | CONET（CN-RMSE）、SCICoNE（Δ） |
| mutation pair 關係 | SCARLET、ConDoR | pairwise ancestral relation error／accuracy（4 類） |

〔推論，依各節整理〕

### B. 「整棵樹完全正確」幾乎沒有人報

- 在讀過的 14 篇（13 篇讀論文，CNT-MD 只讀 repo）中，**沒有一篇報告「完全重建的樹」占多少比例**〔論文〕。
- 最接近的有兩個：
  - Pharming 的 CNA／SNV tree recall：每個 segment 或每個 SNV 的子樹完全相同的比例。
  - ConDoR 的說明：E=1 等於 gain 邊上的樹相同，但只報中位數。
- 這和本 repo「clone 數優先、樹的歷史為最終目標」（memory：close-ccf-goal、clone-level-not-pair-scores）的取向不同。這些論文多用 pair 層或 split 層的分數〔推論〕。

### C. haplotype／allele 真值的三種定義

| 定義 | 方法 | 說明 |
|---|---|---|
| **全基因組一致的親本 homolog** | MEDICC2（2×22 條、hap2 不可 deletion）、CNETML waiting-time 模式（G_d=[G,G]）、SISTEM（allele 0／1）、CNAsim（DICE 的描述；程式未核對） | 起始就有兩套 homolog，事件作用在某一套上，標籤沿樹遺傳 |
| **每個 segment 內的 (x,y)** | Pharming／clonesim | segment 獨立、沒有染色體歸屬；跨 segment 的 x 不保證是同一親本〔推論〕。SNV 以 50% 獨立選 x 或 y〔論文＋程式 `phylogeny.cpp:602`〕 |
| **單一 SNV 位點的 ref／alt allele** | COMPASS | CNA 影響哪個 allele 由每個 SNV 各自隨機決定（`generate_synthetic_data.py:87`），同一 region 內也不一致 |
| 沒有 | SCARLET、ConDoR、CONET、SCICoNE、Lazac、MEDALT、sitka、CNT-MD | total CN 或 profile 編號 |

- **重點**：有 haplotype 真值的模擬器中，**沒有一篇用指標評估「SNV 落在哪條 haplotype」**。
  - Pharming 明確在 SNV tree recall 與 genotype similarity 中「ignoring allele-specificity」。
  - COMPASS 的 MP3 標籤不含 allele。
  - 唯一用到 haplotype 真值的指標，是 Pharming 的 CNA tree recall（節點標 (x,y)）和 CNETML 的祖先狀態比例。兩者都是 CN 的 haplotype，不是 SNV 的 haplotype〔論文＋推論〕。
  - 這個判斷只限於本組 14 個方法；其他組的方法另見各組報告〔推論〕。

### D. 觀測噪音的強弱

- **真值 CN 直接當輸入、無噪音**：MEDICC2（樹評估）、Lazac、DICE 的 MEDICC2 子集、SISTEM S.10（沒提到噪音）、CNETML 預設。這些實驗只測「從正確的 CN 建樹」，不測 CN calling〔論文〕。
- **CN 層噪音**：MEDALT（±1 bin）、DICE／CNAsim（boundary、jitter，照 Mallory 2020 校準）、sitka（uniform、doubling、jitter）、CNETML（Poisson 替換、混合）、Pharming（CN error ε）。
- **read 層**：Pharming（Poisson＋binomial 或 beta-binomial）、SCARLET、ConDoR（beta-binomial、ADO、缺值）、COMPASS（NB depth、dropout、doublet）、SCICoNE（Dirichlet-multinomial）、CONET（常態化的 corrected count）。
- 沒有一個是 long read，也沒有 read 上的 SNV 共現〔論文＋程式〕。

### E. 模擬器之間的借用

- **CONET 的模擬器**被 Lazac 拿去改：換掉樹結構，改用 Cassiopeia。SCICoNE 指出 CONET 的模擬等於給了 CONET 較高的 depth。
- **CNAsim** 被 DICE 使用（同一作者）。**SISTEM** 拿 DICE-bar 做示範（同一作者）。
- **MEDICC2 的模擬器**被 DICE 使用，但 MEDICC2 自己的 Zenodo 封存沒有這份程式。
- **Mallory 2020** 的模擬器被 sitka 使用。
- **clonesim** 被 Pharming 使用（同組，論文沒寫名稱）。
- 自寫模擬器評估自己的方法，是這組的常態。DICE 是少數主動用「別人的模擬器」做 apples-to-apples 比較的方法〔論文〕。

## 未完成與限制

- 沒讀：COMPASS Supp Note 4.1、CONET Additional file S5、SCICoNE Supp Appendix E、MEDALT Additional file Fig. S3、CNT-MD RECOMB 正文、CNT（2016）。
- 沒核對：CNAsim 程式、Mallory 2020 模擬器程式。
- Pharming 只讀 bioRxiv v1；clonesim HEAD（2025-06）比論文晚，beta-binomial 與 binomial 的差異沒有回溯 commit 歷史。
- 所有程式行號都是 2026-11-20 clone 的 HEAD，不保證等於論文發表時的版本。
- MEDICC2 基因組層模擬器：在 Zenodo 9b400ef、GitHub ICCB-Cologne/medicc2 04e9bfe（grep `simulat`）、WebSearch（"MEDICC2 genome evolution simulation code github"）都沒找到。

## 來源連結

- MEDICC2：doi:10.1186/s13059-022-02794-9；Zenodo 10.5281/zenodo.7300106。WebSearch 結果：[pypi medicc2](https://pypi.org/project/medicc2)、[bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2021.02.28.433227.full.pdf)
- Pharming：bioRxiv 10.1101/2024.11.17.623950；https://github.com/elkebir-group/Pharming；https://github.com/elkebir-group/clonesim
- SCARLET：PMC7451135（doi:10.1016/j.cels.2020.04.001）；https://github.com/raphael-group/scarlet
- ConDoR：PMC10688497（doi:10.1186/s13059-023-03106-5）；https://github.com/raphael-group/constrained-Dollo
- COMPASS：PMC10427627（doi:10.1038/s41467-023-40378-8）；https://github.com/cbg-ethz/COMPASS
- CONET：PMC9185904（doi:10.1186/s13059-022-02693-z）；https://github.com/szczurek-lab/CONET
- SCICoNE：PMC11897432（doi:10.1093/bioinformatics/btaf072）；https://github.com/cbg-ethz/SCICoNE
- Lazac：PMC10662746（doi:10.1371/journal.pcbi.1011590）；S1 Text；https://github.com/raphael-group/lazac-copy-number
- CNETML：PMC10283241（doi:10.1186/s13059-023-02983-0）；https://github.com/ucl-cssb/cneta
- MEDALT：PMC7901082（doi:10.1186/s13059-021-02291-5）；https://github.com/KChen-lab/MEDALT
- DICE：PMC11638338（doi:10.26508/lsa.202402923）；https://github.com/samsonweiner/DICE
- sitka：doi:10.24072/pcjournal.292（PDF）
- SISTEM：PMC12701798（doi:10.1093/bioinformatics/btaf634）與補充 PDF；https://github.com/samsonweiner/sistem
- CNT-MD：https://github.com/raphael-group/CNT-MD
- PubMed ID 轉換：PubMed（NCBI ID converter）
